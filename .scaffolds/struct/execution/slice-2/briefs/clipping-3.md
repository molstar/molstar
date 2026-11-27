# Lane CLIPPING-3: one representations field, clipping's feature file split

**Model**: strong. **Owner**: CLIPPING-2's agent if warm, else a fresh one (rebuild from the CLIPPING-2 row in
`findings.md`). **Base**: `struct-viewer`, in the worktree given at launch (already reset and installed). Branch
`struct/clipping-3`. Beside you: the lane named at launch.

**Why**: the author, 2026-11-27, with a screenshot of New cuts' Through chips ("cartoon", "ball-and-stick"): "this might
not work very well if there are many representations; and also missing select none/all options". And
`plugin/src/features/clipping/index.ts` is 810 lines after CLIPPING-2 (`file-size`). [loop.md](../loop.md) › Layout is
checked.

**Items**, a commit at each, a test each that fails on the parent:

1. **One representations field** (in ui if generic, else the viewer): closed, a summary ("Cartoon, Ball & Stick",
   "All representations", "2 of 7"); open, a checklist with All and None first, the types by the registry's labels
   (never ids), a search past a few (the sequence band's chain picker's pattern; reuse it). Used by New cuts' Through, a
   cut's Cuts through, and Selection's Representations (Color and the other look sections), wherever a list of
   representations is picked. Proof: jsdom tests (All, None, search, labels, the summary at 1, 2, many and all); the
   layout check on Selection with seven representations.
2. **`features/clipping/index.ts` split** under 800 lines along its seams (commands, placement, the kept-whole part),
   no behavior change. Proof: the clipping tests unchanged and green.
3. **Specs**: ui's (the field) or the viewer's, the Clipping and Selection sections.

**How**: headless first; the layout rules (`pnpm check:layout --filter struct-viewer-selection`, never beside a test
run); nothing new in the plugin's minimal spec (+145.3 of +147 kB) or the app's start (4,914,000): measure. Code and
specs cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/clipping-3`. Touches the Clipping section, Selection's look sections' representation
pickers, ui's form parts for the field, the plugin's clipping feature (the split). Not the selection model
(SELECTION-ANY, beside you).

**Rules**: headers (`@author David Sehnal <david.sehnal@gmail.com>`, 2026); hot files never staged; never `git stash`;
no network; no browser pane; leave nothing running, and wait for background work before ending your turn.

**Checks**: as EXPORT's brief (`briefs/export.md` › Checks), with `apps/struct-viewer` in the test filter and
`codes.test.ts` run.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused.

**Report** (under 200 words): commits; each item with its proof; checks; the changelog text; what to look at in the
pane (Selection › Clipping › New cuts with seven representations: All, None, a search; Color's Representations).
