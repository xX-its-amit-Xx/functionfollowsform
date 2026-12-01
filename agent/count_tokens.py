"""Exact token count of a prompt file, from the Anthropic token-counting endpoint.

A characters-divided-by-four estimate is wrong in both directions here, and badly wrong for the
menu, whose entries (`G56K`, `R24C`) are short, dense and split into several tokens each. The
preamble has a stated budget, so the number that matters has to be measured rather than estimated.

Reads ANTHROPIC_API_KEY from the environment only. Never prints it.

  python -I agent/count_tokens.py <file> [more files...] [--model claude-sonnet-5-5]
"""
import json
import os
import sys
import urllib.request

URL = "https://api.anthropic.com/v1/messages/count_tokens"


def count(text, model):
    key = os.environ.get("ANTHROPIC_API_KEY")
    if not key:
        sys.exit("ANTHROPIC_API_KEY is not set.")
    body = json.dumps({"model": model, "messages": [{"role": "user", "content": text}]}).encode()
    req = urllib.request.Request(URL, data=body, headers={
        "content-type": "application/json", "x-api-key": key, "anthropic-version": "2023-06-01"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.load(r)["input_tokens"]


def main():
    args = [a for a in sys.argv[1:]]
    model = "claude-sonnet-5-5"
    if "--model" in args:
        i = args.index("--model")
        model = args[i + 1]
        del args[i:i + 2]
    for path in args:
        text = open(path, encoding="utf-8").read()
        n = count(text, model)
        print(f"{path}: {n} tokens, {len(text)} characters, "
              f"{len(text) / n:.2f} characters per token")


if __name__ == "__main__":
    main()
