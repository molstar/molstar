# Lane ROWS: cut text, `data-*`, small parts

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/rows`. Beside you: LEGEND (`ui/legend`: `components/legend/` only) and LIST (`ui/list`: a new `components/list/`); you never edit their folders.

**Why**: slice-4's plan (`.scaffolds/ui/execution/slice-4/plan.md`), Gate 0 agreed by the authors 2026-12-06 ("Yes, as
recommended").

**Read first**: `.scaffolds/ui/design/components.md` C1, C7, C12 (Decision, Defaults, In the specs); `components/tooltip/tooltip.ts`
(`data-tip-overflow`, `data-tip-row`), `shell/view-frame.tsx` (`ViewRow`'s row tip), `components/tree/tree.tsx`
(`TreeRowView`), `components/toolbar/toolbar.tsx`, `status/selection-bar.tsx`, `components/button/button.tsx`
(`Button`, `OverlayButton`, `ActionToolbar`), `components/playback/playback.tsx` (`StepCard`); the styles spec § 10 and
§ 5, the tree spec.

**Items**, each with a test that fails on its parent (a test of what already stands passes on the parent and is your
first commit; say which is which):

1. **Cut text everywhere** (styles § 10, shared patterns): a row's label and description (`ViewRow`, `TreeRowView`),
   the toolbar's words and a selection bar's words show their whole text on hover only while cut, through the tooltip
   layer's rule; a row joins label and description with " · "; never over a title the element has. First pin what
   stands (`ViewRow`'s row tip, the elements that take `data-tip-overflow` now), then add the missing callers. Test on
   laid-out boxes (a cut and an uncut case; a test that only fakes `clientWidth` is not enough). The legend's entries
   are LEGEND's.
2. **`data-*` passed** on `Button`, `OverlayButton` and `ActionToolbar` items (`` [key: `data-${string}`]:
   MaybeReactive<string | undefined> ``), written as attributes, a reactive one followed, `undefined` removing it; said
   in the props' comment.
3. **Small parts** (styles § 10): `Meter` (a new `components/meter/`: a small horizontal bar with a value and its
   label, `role="meter"` with `aria-valuenow`/`min`/`max`, 4 px high, its track the sunken surface, its fill the
   accent); a toolbar holding a caption and a badge as one item (one Tab stop, one accessible name); `StepCard`'s
   `textSize`. A story each.

**How**: no app word in `packages/ui` (no Struct\* or Seq\* concept, kind, default or word: the test of a name is a
third app with another domain); a look correction takes the narrowest token; every class defined (styles § 9); a part
that removes the focused element says where the focus goes and its test reads `document.activeElement` after a keyboard
press (dom § 7); a change to what an app draws lists every composition site (a search, in Struct\* and Seq\*) and what
changes there, the app's tests on the real part; a file grown past 800 lines is a question in the report; headers on
new and modified files (the Mol\* header, the year range ending 2026, `@author David Sehnal <david.sehnal@gmail.com>`
added after the existing authors).

**Where**: a worktree on `ui/rows` (`.claude/worktrees/ui-rows`). Touches `packages/ui/src/` (tooltip, view-frame's row, tree's row view, toolbar, selection bar, button, a new meter,
playback's `StepCard`). Hot files never staged:
`pnpm-lock.yaml`, every `package.json` (name the export entries you need in the report), `scripts/workspace/inventory.json`,
`.v6/changelogs/`, `.scaffolds/ui/`. Your own temporary folder `scratchpad/rows-lane/`, never another's. Write only in
your worktree. Never touch the network. Never use `git stash`. Never merge another branch into yours. Code, comments,
tests and specs never cite the scaffold (no `.scaffolds/` path, no design file or item names like "C2", no lane or
slice names).

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count; `npx tsc
-b --force` once at the start; every perf or size row past its baseline named in the report:

```sh
pnpm test:unit packages/ui packages/struct apps/struct-viewer packages/seq
pnpm test:medium
npx tsc -b
pnpm lint
pnpm format:check
pnpm -C packages/ui styles:check
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/ui
node scripts/workspace/check.mjs
pnpm -C packages/ui test:perf
pnpm -C packages/ui size
```

**Commit as you go**: one commit an item (`git commit -- <paths>`), messages `@molstar/ui: …`, the trailer
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` in its own paragraph at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 450 words): commits; each item with its proof and how its test failed on the parent (or that
it pins what stands); each check with its exit code and test count; every size and perf row; every composition site of a
changed part and what changes there; export entries needed; the changelog text.
