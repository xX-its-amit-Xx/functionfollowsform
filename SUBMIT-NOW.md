# Submit: the four steps, in order

**Where:** https://docs.google.com/forms/d/11EG7PvhreI0KJtYmBo60a9e8YBN0tnorykAFQIG7Zps/viewform
(the link is in `starter/SETUP.md` line 126). Each submission REPLACES the one before, and the
organizers run the latest one that passes — so submitting now costs nothing.

## 1. Make the Google Doc (only you can do this)
Create a Doc, paste the whole of `SUBMISSION.md` into it, and **share it with
`kchafloq@broadinstitute.org` and `sdufays@broadinstitute.org` as EDITORS** — not viewers. That Doc
is where the overnight scores get written, so without it there is no result even if the code is in.

## 2. Upload these two files
```
D:\Users\ashenoy00000\.antigravity-ide\functionfollowsform\starter\sandboxes\ffff-proto4\ffff-proto4.public.tar.gz
D:\Users\ashenoy00000\.antigravity-ide\functionfollowsform\starter\sandboxes\ffff-proto4\ffff-proto4.private.tar.gz
```
Or give the form the repository link instead of the public archive:
<https://github.com/xX-its-amit-Xx/functionfollowsform> — if it is private, add `kev489` and
`sdufays` as collaborators.

## 3. Paste these lines into the form
```
Sandbox: ffff-proto4
Public archive: ffff-proto4.public.tar.gz sha256:3c26f3d0e495e02f2eafa782cd3fbd2091f28babebf24438cdb7e17d29d4d2ef
Private archive: ffff-proto4.private.tar.gz sha256:afc51f0e4d6dbb0e4fa4c4fab5acd84f772d33e4ac9a3f3c29c6d7a087c18cc1
Checked with: check 0.1.0, policy 1.0 (hackathon), quick mode
GPU needed: no
```
Public archive 13 files, 42,049 bytes. Private archive 7 files, 28,928 bytes.

## 4. One thing in the box needs YOUR word, and it is 30 seconds
`ffff-proto4` has **0 hard failures and 0 errors**, but six flag notes are attributed to the
assistant, and BroadBox never accepts an assistant-attributed note as the scientist's answer. Two of
them (**D2** and **E16**) are scientific judgements, so the box reads *"not ready for review"* until
they are yours.

Open `starter\sandboxes\ffff-proto4\sandbox.json`, find `check_notes`, read the **D2** and **E16**
notes, and **delete the `"by": "assistant"` line from each** if you agree with what they say. Then,
in that folder:
```
uv run broadbox pack
```
That reprints new digests — use those instead of the ones above.

**D2** says the reference strategy does not beat a guess on task 1, that this was measured rather
than tuned away, and that the same code beats every free rule on task 2.
**E16** is BroadBox's own question about the web leak: the answers are public and one GET away, so
under the default variant tasks 1 and 2 are retrieval rather than discovery.

## Fallback, if anything above goes wrong
`ffff-proto2` is already **"Ready for review"** with no outstanding notes. Submit it instead:
```
Sandbox: ffff-proto2
Public archive: ffff-proto2.public.tar.gz sha256:2fc4294b7c86424de2368fd75c21ef9837887e7462e7ba66a2aa73d67cbd20a1
Private archive: ffff-proto2.private.tar.gz sha256:76886bc944aec304a9400d54b79496418b015267f831d67b7dfb36433b011576
```
in `starter\sandboxes\ffff-proto2\`. It is the older cross-gene design, so it is a weaker box, but it
needs nothing from you.

## Worth telling the organizers, in the Doc or the form
- Their `check` has two mutually exclusive tests: **B2** wants invalid answers refused before the
  lock, **D1** requires BroadBox's own uninformed answer to lock — and that generated answer is
  invalid under our rules, so satisfying one fails the other.
- Their pipeline raises `RunStateError` rather than reporting when an example answer locks only the
  first of three stages. `.broadbox/check-report.json` is kept for them.
