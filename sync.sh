#!/usr/bin/env bash
# Regenerate the dashboard from every folder, deploy it, and commit whatever changed.
# Run from the repository root:  bash sync.sh ["commit message"]
set -euo pipefail
cd "$(dirname "$0")"
python -P groundtruth/validate.py
python -P dashboard/build_status.py
( cd dashboard && npx wrangler deploy | tail -2 )
git add -A
if git diff --cached --quiet; then echo "nothing to commit"; else
  git commit -q -m "${1:-sync: dashboard, decisions and ground truth}"
  git push -q origin HEAD && echo "pushed"
fi
