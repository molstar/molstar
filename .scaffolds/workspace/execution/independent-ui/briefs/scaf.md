# Lane SCAF: the scaffold checks green, and the guides say the one command

**Size**: normal. On the work's branch itself, in the work's worktree. Commit by path.

**Goal**: `node .scaffolds/_method/_checks/check.ts --instance .scaffolds/<ui|core|seq|struct> merge --only scaffold` exits
0 for all four, so a red one means something.

**Items**, a commit at each:

1. **The checks leave closed history alone**: a record and a closed work folder are never edited, so `principles-ids`,
   `closed-work` and the rest report nothing there that only an edit of it could cure (as `links.ts` does: said, not
   failed). `principles/` is a copy edited only as its manifest's provenance says: prefer the method's side (an argument
   `check.ts` passes, an instance's JSON). ui's slice-9 is built and merged: its folder is closed or its state says so.
   Proof: a planted case for each check that learnt something still fails in an open folder.
2. **What is live is fixed**, not exempted: citations in designs, code and stories that name a scaffold's file or a `§` id
   cite the `_spec` section holding the decision; where a spec's own name collides with a design's file name
   (`security.md`), the check learns the difference. `primitives.ts` at 1504 lines: baseline or a split of what is plainly
   separate. seq's check flags the other packages' `AGENTS.md` pointers and specs: its scope is seq's packages.
3. **The type error** in `packages/seq/viewer/src/_test/search-letters.test.ts:30`.
4. **The guides**: the `AGENTS.md` of ui, core, seq, struct give the one command first; the single checks only as what it
   runs. No list kept twice.
5. **Two public mentions of another project** removed: `.changelogs/v6/changes.md:146` and
   `packages/seq/storybook/src/_stories/design/addressing.mdx:17` (the sentence stays true in general words).

**Rules**: `.scaffolds/_method/loop.md`, Always. Nothing you write names the project those two mention.
**Report**, under 250 words: commits, each item with its proof, what was exempted and why.
