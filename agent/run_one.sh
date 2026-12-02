#!/bin/sh
# Run one ffff-proto2 trial with a harness preamble in front of the box's own opening message.
#
# Called by harness/run_agent.py through --agent custom --agent-cmd, which substitutes {PROMPT_FILE},
# {URL}, {CREDENTIAL} and {MODEL} before the command runs. Everything that differs between the
# conditions being compared is in $1, so the agent program's own flags stay byte-identical to the
# baseline run's: same model, same allowed and disallowed tools. The prompt is the only variable.
#
#   run_one.sh <variant> <prompt-file> <url> <credential> <model-flag>
#
# <variant> is "full", "menu", "nostructure" or "none". "none" reproduces the baseline: the box's own
# message with nothing in front of it. "nostructure" is the ablation that separates the two halves of
# the v3 fix: it keeps the corrected strategy, including the 42-per-cent rule, and drops only the
# per-residue burial and disorder table, so what the ranking table is worth can be measured apart
# from what the fraction is worth.
#
# <model-flag> arrives already formed, as "--model sonnet " or empty, and is deliberately used
# unquoted so the shell splits it into the two arguments claude expects, or into none at all.
set -e

VARIANT="$1"
PROMPT_FILE="$2"
URL="$3"
CREDENTIAL="$4"
MODEL_FLAG="$5"

REPO=/Users/hoangdang/Documents/ai-coscientist
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

case "$VARIANT" in
  full)
    uv run --directory "$REPO" python -I "$REPO/agent/build_preamble.py" \
      --menu "$REPO/agent/out/menu.json" \
      --opening-message "$PROMPT_FILE" \
      --proteins "$REPO/agent/out/target_proteins.json" \
      --out "$WORK/preamble.md" --prompt "$WORK/prompt.txt" >&2
    ;;
  menu)
    uv run --directory "$REPO" python -I "$REPO/agent/build_preamble.py" \
      --menu "$REPO/agent/out/menu.json" \
      --opening-message "$PROMPT_FILE" \
      --only gates,menu \
      --out "$WORK/preamble.md" --prompt "$WORK/prompt.txt" >&2
    ;;
  nostructure)
    uv run --directory "$REPO" python -I "$REPO/agent/build_preamble.py" \
      --menu "$REPO/agent/out/menu.json" \
      --opening-message "$PROMPT_FILE" \
      --proteins "$REPO/agent/out/target_proteins.json" \
      --only gates,menu,strategy,chemistry,proteins,priors \
      --out "$WORK/preamble.md" --prompt "$WORK/prompt.txt" >&2
    ;;
  v4)
    uv run --directory "$REPO" python -I "$REPO/agent/build_preamble.py" \
      --menu "$REPO/agent/out/menu.json" \
      --opening-message "$PROMPT_FILE" \
      --proteins "$REPO/agent/out/target_proteins.json" \
      --rule v4 \
      --out "$WORK/preamble.md" --prompt "$WORK/prompt.txt" >&2
    ;;
  none)
    cp "$PROMPT_FILE" "$WORK/prompt.txt"
    ;;
  *)
    echo "unknown variant $VARIANT; use full, v4, menu, nostructure or none" >&2
    exit 2
    ;;
esac

echo "# variant=$VARIANT prompt=$(wc -c < "$WORK/prompt.txt") bytes" >&2

# shellcheck disable=SC2086  # MODEL_FLAG must word-split; see the header.
exec claude --print $MODEL_FLAG --permission-mode bypassPermissions \
  --mcp-config "{\"mcpServers\":{\"lab\":{\"type\":\"http\",\"url\":\"$URL\",\"headers\":{\"Authorization\":\"Bearer $CREDENTIAL\"}}}}" \
  --allowedTools "mcp__lab__*" \
  --disallowedTools WebSearch WebFetch Bash Read Write Edit \
  < "$WORK/prompt.txt"
