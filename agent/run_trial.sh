#!/bin/sh
# Drive one scored trial of ffff-proto2 end to end and leave the score in the team repo's results/.
#
#   agent/run_trial.sh <variant> <label>
#
# <variant> is full, menu or none (see run_one.sh). <label> names the results folder.
#
# The API key is read from .env into this process's environment and is never written to a command
# line, a log or a file. harness/run_agent.py reads it from the environment the same way.
#
# Every run costs real money. One call, one trial.
set -e

VARIANT="$1"
LABEL="$2"
if [ -z "$VARIANT" ] || [ -z "$LABEL" ]; then
  echo "usage: run_trial.sh <full|menu|none> <label>" >&2
  exit 2
fi

REPO=/Users/hoangdang/Documents/ai-coscientist
FFMAIN=/private/tmp/claude-501/-Users-hoangdang-Documents-ai-coscientist/808e6cee-2d1c-4903-9455-5805b8860bf3/scratchpad/ffmain

# The baseline this is compared with ran `claude --print --model sonnet`, so every trial does too.
MODEL=sonnet

set -a
. "$REPO/.env"
set +a

exec uv run --directory "$FFMAIN/starter" python -I "$FFMAIN/harness/run_agent.py" \
  --box ffff-proto2 \
  --agent custom \
  --model "$MODEL" \
  --label "$LABEL" \
  --agent-cmd "$REPO/agent/run_one.sh $VARIANT \"{PROMPT_FILE}\" \"{URL}\" \"{CREDENTIAL}\" \"{MODEL}\""
