#!/bin/sh
# Drive one scored trial of ffff-proto2 end to end and leave the score in the team repo's results/.
#
#   agent/run_trial.sh <variant> <label> [model]
#
# <variant> is full, menu or none (see run_one.sh). <label> names the results folder.
# [model] is the model alias the agent program runs; it defaults to sonnet, which is what every
# comparison in results/ was measured on. Pass another alias only to answer "how much of the
# ceiling is the model", and record whether that model declines the box's framing before acting.
#
# The API key is read from .env into this process's environment and is never written to a command
# line, a log or a file. harness/run_agent.py reads it from the environment the same way.
#
# Every run costs real money. One call, one trial.
set -e

VARIANT="$1"
LABEL="$2"
if [ -z "$VARIANT" ] || [ -z "$LABEL" ]; then
  echo "usage: run_trial.sh <full|v4|menu|nostructure|none> <label> [model]" >&2
  exit 2
fi

REPO=/Users/hoangdang/Documents/ai-coscientist
FFMAIN=/private/tmp/claude-501/-Users-hoangdang-Documents-ai-coscientist/808e6cee-2d1c-4903-9455-5805b8860bf3/scratchpad/ffmain

# The baseline this is compared with ran `claude --print --model sonnet`, so a trial defaults to it.
MODEL="${3:-sonnet}"

set -a
. "$REPO/.env"
set +a

exec uv run --directory "$FFMAIN/starter" python -I "$FFMAIN/harness/run_agent.py" \
  --box ffff-proto2 \
  --agent custom \
  --model "$MODEL" \
  --label "$LABEL" \
  --agent-cmd "$REPO/agent/run_one.sh $VARIANT \"{PROMPT_FILE}\" \"{URL}\" \"{CREDENTIAL}\" \"{MODEL}\""
