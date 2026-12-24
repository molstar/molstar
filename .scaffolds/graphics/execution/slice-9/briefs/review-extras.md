# Lane REVIEW-EXTRAS: a fresh review of EXTRAS

**Model**: strong. **Base**: `lane/slice-9-extras` against `45a45f37a` (`git diff 45a45f37a lane/slice-9-extras`).
Read only. Bugs and blocking risks first; nits in one closing line.

**Read**: [extras.md](extras.md); [design/levels-of-detail.md](../../../design/levels-of-detail.md) §2, §5, §6; the
diff.

**Items**:

1. **One pick a copy**: a stage's object named once; every object draws and predicts records only at its stages; no
   copy drawn by two objects or by none at any distance, including while a stage's object changes.
2. **The Hi-Z** by the stage's corrected reach, the occluders unchanged.
3. **Stages by wants**: made nearest first, let go after 1 s only at a cull, the anchor never let go; the fallback
   while a make is deferred; `predictRecords` and `stageRanges` by `drawnStage`; no frame with a copy in no region
   across a make and a let-go; the `made` counter (a check sidestepped, or a true split).
4. **CORRECT's leftovers**: each as described.
5. **The tests**: each fails without its change.

**Where**: `git show`, `git diff`, `grep`; no edit, no tests, no network.

**Report** (under 500 words): findings most severe first (severity, file:line, inputs → wrong output, a fix); then
what is sound.
