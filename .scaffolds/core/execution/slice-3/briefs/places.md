# Lane PLACES: insert, remove and move by index among siblings with no id

**Model**: strong (patches' inverses, diff's and merge's laws). **Base**: `claude/core-repr-needs-2-694a35` at the
orchestrator's head (`git reset --hard claude/core-repr-needs-2-694a35` first; `git log --oneline -1` shows the commit
adding this brief or later). Branch `core/places` in `.claude/worktrees/core-places`. Nothing beside you.

**Why**: slice-3, stage 2; [child-places](../../../design/child-places.md), P1–P4 (Gate 0, 2026-12-09: "Agree as
recommended"; the review's calls: "Accept all six").

**Read first**: the design whole (it is the rule; this brief does not restate it); [change-classes](../../../design/change-classes.md)
C1–C2; `repr`'s spec: patches.md whole, merge.md, README › Identity and Addresses; the files the design's Consequences
names.

**Items**, a commit at each:

1. **The shapes**: `Place`'s `{ index }`, `child` on `remove` and `move`, `MoveOp.rename` refused on an id-less
   child, `ChildPlace`, `Changes.madeChildren`/`removedChildren`, `ClassedChange.child`; `patchKinds` and the patch as
   a tree (`:index`, `:child`); the issues. Proof: `language.ts` round trips; issue tests per the design's Issues
   bullet.
2. **The patch work**: one form per parent read before each op; the index ops and their inverses; lineage by old index
   (net `Changes`, `reordered`); the ref index's sites and chunks below id-less children by old index; link integrity's
   same-place exception and the restoring sets by lineage; remark ops at `['children', i]` recorded on the child. Proof:
   patch conformance cases (`patch/conformance.ts` or a new `conformance-places.ts` it includes) for each op by index,
   with inverses, under a parent of id-less children only and of mixed children, sequences of several index ops under
   one parent, a ref in an id-less sibling followed through a later move in the same patch, a remark then an insert; a
   seeded property: random index-op patches under id-less parents, the inverse law against an independent oracle (the
   list edited by hand), 30 quick seeds and a medium sweep at 100×.
3. **The override run**: `readIdOps` and the override dry run read index ops as the patch work does. Proof: a
   definitions conformance case: a use's `set` inserting and removing by index among an instance's id-less children.
4. **Classes**: P3. Proof: `classes` tests for each case of P3, totality kept (every `Changes` entry in a class).
5. **`diff`**: P2 (the form by parent, the matching walk and its tie-break, the 10^6 bound, emission). Proof: diff's
   seeded laws (`apply(a, diff(a, b)) = b`, the inverse law) with id-less children in their generators and a medium
   sweep; a test that a diff of trees with id'd children only is unchanged from the parent's output; the bound's
   fallback.
6. **`merge3`**: P4. Proof: merge's laws (symmetry up to sibling order one side alone inserted, `merge3(b, b, y) = y`,
   `merge3(b, x, b) = x`) with id-less children in the generators, medium sweep; conflict cases per the P4 bullets.
7. **The spec**: the design's In the specs rows (patches.md › Patches; merge.md › Merge), rules and reasons only.

Every new test is shown failing on the parent (or with its fix reverted). The pinned hash test is never edited; no
stored hash moves. Never use `git stash` (shared with other worktrees): revert a file by `git show` or a scratch copy.

**How**: reuse core's helpers (`data/int`, `data/util` sorting); a file past 800 lines is a question (`patch/work.ts`
and `patch/diff.ts` are near it: split along a seam first, no behaviour change, in its own commit, if needed).
Performance: measure the parent first: `diff.heavy.test.ts` (a 10^5-node tree with no id-less child within 2 % of the
parent); add the plan's two rows (a parent of 10^4 id-less children, one inserted, one removed, one changed: four ops
out, linear; an insert by index into a parent of 10^4 children applied and inverted, linear as an insert by `after`)
as heavy tests with bounds; `scale.test.ts`'s ref index build within 2 % of the parent. Heavy runs one at a time with
nothing else of yours running.

**Where**: the worktree on `core/places`. Touches `packages/core/src/repr/{schema,patch}/**` and their tests, and the
spec sections above. Out of scope: `tree/`, codecs, `def/` (unless the override run needs it: say so), the work
folder, `.v6/changelogs/`, `package.json`, the lockfile, `TODO.md`. Headers: every file you modify gets
`@author David Sehnal <david.sehnal@gmail.com>` if not already there and its copyright years extended to 2026. Never
touch the network; logs in your own space, files `places-*`.

**Checks**, each from the worktree root, green only on exit 0 with a non-zero count; `npx tsc -b --force` once at the
start: `pnpm test:unit packages/core` (edit loop), `pnpm test:unit`, `pnpm test:medium`, `npx tsc -b`,
`node scripts/workspace/assets.mjs`, `pnpm lint`, `pnpm format:check`, `pnpm check:workspace`,
`node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/core`,
`node .scaffolds/_method/_checks/no-design-citations.ts --instance .scaffolds/core`,
`pnpm test:heavy packages/core/src/repr` (after `npx tsc -b`). Green at the base (quick 19,228, medium 1,098, `repr`
heavy 48; the S-expression read row fails under another process's load: run heavy alone).

**Commit as you go** (`git commit -- <paths>`), messages ending with
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`. **Stop when** green, or a check failed twice after a fix,
or a step is refused (report it), or a stored hash would move (stop and ask).

**Report** (under 1000 words): commits; each item's proof and its failing run; checks with exit codes and counts; the
measurements, parent and yours; changed expectations with why; what you left out; drift; the changelog line.
