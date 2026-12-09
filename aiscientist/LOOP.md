# Standing instructions for the 15-minute loop

Every tick does ONE bounded unit of work and leaves the repository in a state a collaborator can
read. A tick that tries to do everything finishes nothing and leaves half-written files.

## Order of business, every tick

1. **Check the machine first.**
   `powershell -NoProfile -File D:\Users\ashenoy00000\.pycharm\Master_Session_Maker\global\resource-guard.ps1`
   - **HALT**: do nothing but save state and say so. Do not start work.
   - **WARN**: reduced mode. At most 3 agents at once, one swarm on the whole machine.
   - **OK**: normal.
   Also check free space on C: - under about 2 GB, stop and report rather than write.

2. **Pull collaborators' work before doing anything.** `git fetch origin`, then list every branch
   with commits not on `main` and read what changed. If a branch holds an idea that bears on our
   tracks, say so in the tick note and, where it is clearly additive, merge it. Never force-push,
   never rewrite someone else's commit, and resolve a conflict by keeping both sides unless one is
   plainly superseded.

3. **Advance exactly one unit**, chosen by what is most blocking. Keep a list in
   `aiscientist/BACKLOG.md`, newest decisions at the top, and take the top unblocked item.

4. **Curate or search something real.** Every tick should add at least one sourced fact, dataset row
   or primary record - with its read method - or say honestly that it searched and found nothing,
   naming what it searched. "Nothing new" is a valid tick result; silence is not.

5. **Update the dashboard.** `python -P dashboard/build_status.py` then deploy. The dashboard is how
   Amit sees this without reading the repo.

6. **Push, with a note a collaborator can act on.** The commit message says what was attempted, what
   it changed, and what is still open. Append one line to `aiscientist/TICKS.md`: the time, the unit
   advanced, what was found, and what the next tick should do.
   **WRITE THE MESSAGE BEFORE YOU RUN `sync.sh`, because `sync.sh` commits and pushes for you.**
   It stages everything and commits with its own generic subject unless you give it yours:
   `SYNC_COMMIT_MSG_FILE=<path to the message> bash sync.sh`. The mechanism has existed since
   2026-12-02 and ticks 560 and 561 both forgot it, landing the tick's work under
   "sync: dashboard, decisions and ground truth" and needing a second commit to carry the note.
   A commit message is only a note a collaborator can act on if it is attached to the change.

## What a tick must never do

- Start a swarm while the guard says WARN and another swarm is running.
- Leave a file half-written. Write to a temp name and move, or write in one call.
- Tune a skill against the **test** box. Validation box only (see HIERARCHY.md).
- Report a number without its measure, or a claim without how its source was read.
- Delete or rewrite another session's data, or another collaborator's branch.
- Claim an email, a push or a deploy succeeded without checking.

## When to stop looping

Stop and say so if: the guard says HALT twice in a row; C: free space is under 2 GB; three
consecutive ticks produce no new sourced fact and no code change; or a collaborator's branch
conflicts in a way that needs a human decision.
