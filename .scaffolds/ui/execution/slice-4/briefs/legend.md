# Lane LEGEND: a legend that acts

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/legend`. Beside you: ROWS (`ui/rows`: tooltip, rows, toolbar, button, meter, `StepCard`) and LIST (`ui/list`: a new `components/list/`); you
never edit their files.

**Why**: slice-4's plan (`.scaffolds/ui/execution/slice-4/plan.md`), Gate 0 agreed by the authors 2026-12-06 ("Yes, as
recommended").

**Read first**: `.scaffolds/ui/design/components.md` C2 (Decision, Defaults, Configuration, Consequences' edge cases) and
`.scaffolds/ui/design/menus-and-selection.md` M1 (a menu per thing); `components/legend/legend.tsx` and its story;
the context-menu spec (how an app opens a menu on an anchor); `components/tooltip/tooltip.ts` (`data-tip-overflow`).

**Items**, each with a test that fails on its parent (a test of what already stands passes on the parent and is your
first commit; say which is which):

1. **What stands pinned**: today's legend (title, items, ramps, folded) drawn and folded as now: a test passing on
   the parent; an entry with none of the new props stays a plain key.
2. **An entry acts**: `LegendItem` gains `id`; `LegendProps` gains `shown?: ReadonlyState<ReadonlySet<id>>` with
   `toggle?(id)` (an eye per entry at its end, `rowState`: a pressed toggle named "Hide <label>" / "Show <label>"),
   `selected?: ReadonlyState<id | undefined>` with `select?(id)` (the label a button, the selected one bold in the
   accent), `menu?(id, anchor)` (a ⋯ per entry on hover and its right-click, the menu the app's), `header?: Child`
   (under the title). Keys: the entries a roving group (one Tab stop, ↑ ↓), Enter selects, Space toggles the eye,
   the menu key and Shift+F10 open the menu. Edge case: entries changing under an open menu close the menu, the
   focus to the legend's entry in its place (dom § 7).
3. **Glyphs and size**: the glyphs `outline` and `hatched` (a pattern for "not stated"); a width between
   `--msui-legend-min` (180) and `--msui-legend-max` (240); its height bounded by its slot, scrolling past it; an
   entry's label cut with its whole text on hover (`data-tip-overflow`).
4. **The legend `_spec`** (`components/legend/_spec/README.md`, § 1 Entries and what else it needs): the rules and
   their reasons; a story `Legend/Acting` (eye, select, menu, header, the new glyphs, light and dark, a narrow slot).

**How**: no app word in `packages/ui` (no Struct\* or Seq\* concept, kind, default or word: the test of a name is a
third app with another domain); a look correction takes the narrowest token; every class defined (styles § 9); a part
that removes the focused element says where the focus goes and its test reads `document.activeElement` after a keyboard
press (dom § 7); a change to what an app draws lists every composition site (a search, in Struct\* and Seq\*) and what
changes there, the app's tests on the real part; a file grown past 800 lines is a question in the report; headers on
new and modified files (the Mol\* header, the year range ending 2026, `@author David Sehnal <david.sehnal@gmail.com>`
added after the existing authors).

**Where**: a worktree on `ui/legend` (`.claude/worktrees/ui-legend`). Touches `packages/ui/src/components/legend/` only. Hot files never staged:
`pnpm-lock.yaml`, every `package.json` (name the export entries you need in the report), `scripts/workspace/inventory.json`,
`.v6/changelogs/`, `.scaffolds/ui/`. Your own temporary folder `scratchpad/legend-lane/`, never another's. Write only in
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

**Report** (under 400 words): commits; each item with its proof and how its test failed on the parent (or that
it pins what stands); each check with its exit code and test count; every size and perf row; every composition site of a
changed part and what changes there; export entries needed; the changelog text.
