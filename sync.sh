#!/usr/bin/env bash
# Regenerate the dashboard from every folder, deploy it, and commit whatever changed.
# Run from the repository root:  bash sync.sh ["commit message"]
set -euo pipefail
cd "$(dirname "$0")"
python -P groundtruth/validate.py
# Never publish or commit while any box leaks its answers. The audit prints what it cannot prove
# as well as what it can; read that section, do not just trust the exit status.
for box_dir in starter/sandboxes/ffff-*; do
  [ -d "$box_dir" ] || continue
  box="$(basename "$box_dir")"
  case "$box" in *backup*|*bak*) continue ;; esac
  if [ -d "starter/sandboxes/$box/private" ]; then
    python -P harness/leak_audit.py --box "$box" | tail -3
    python -P harness/leak_audit.py --box "$box" > /dev/null || { echo "LEAK in $box: stopping"; exit 1; }
  fi
done
# The glob is ffff-* and NOT ffff-proto*. After the proto4 incident - the organizers received our
# private archive and could not find the sandbox, because the mirror listed boxes by name - this was
# changed from a hardcoded list to a glob. The glob was then written to the names that happened to
# exist, so ffff-val, the validation box, was invisible to our own repo for a day. A glob fitted to
# today's names is the same bug as a list. Boxes live in starter/, which is an embedded clone of the
# ORGANIZERS' repository: our commits cannot carry anything inside it, so this mirror is the only copy
# of a box that exists in our own history.
python -P - <<'PY'
import glob, shutil, os
skip={"private","local",".broadbox","__pycache__","runs"}
for s in sorted(glob.glob("starter/sandboxes/ffff-*")):
    if not os.path.isdir(s):
        continue
    box = os.path.basename(s)
    if "backup" in box or "bak" in box:
        continue
    d = os.path.join("sandboxes", box)
    if os.path.isdir(d):
        shutil.rmtree(d)
    shutil.copytree(s, d, ignore=lambda p, n: [x for x in n if x in skip or x.endswith((".tar.gz", ".pyc"))])
print("sandboxes mirrored without private/")
PY
python -P dashboard/build_status.py
( cd dashboard && npx wrangler deploy | tail -2 )
git add -A
if git diff --cached --quiet; then echo "nothing to commit"; else
  git commit -q -m "${1:-sync: dashboard, decisions and ground truth}"
  git push -q origin HEAD && echo "pushed"
fi
