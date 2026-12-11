# SHELL (strong): the carried shell, stage and cost items

With `common.md`. Beside you: PARTS (components' trees, table, params, legend, command menu, status stories): touch none
of those. You own `packages/ui/src/shell/`, `packages/ui/src/stage/` and their stories. Model: strong.

1. **A stage's slot insets** (`shell.md` D1 "A stage's slot insets"): `ShellModel.stageInsets`, `contentInsets` less
   `stageChrome`'s top and bottom, one value, a new one only when an edge moves. The shell spec's bold lead "**A stage's
   slot insets**" (§2.1, after "The content share's insets"). The stories' hand merge (`stageInsets` in
   `shell/_stories/placements.tsx`, used by `drag-handle.tsx`) replaced by it; search every `insets={` given to a
   `Stage` in `packages/ui`, `packages/struct`, `apps/struct-viewer`, `packages/seq` and say which take the content's
   port insets under `over`; move the ones under `over` (Struct\*'s only if its docking is `over`). A test: under `over`
   with a pane docked right, the value's right is the pane's width and its top excludes the stage's line.
2. **The band cap allocates nothing with instance refs**: `bands.ts`' fast path reads `viewIdOf(ref)` (a `slice` for
   `id#key`) per open band per write. Make it allocation-free for instance refs too, and add the perf row
   "free: splitter frame in over, an instance band (layout only)" (or extend `free.quick.ts`) proving 0 B over the
   plain row's baseline. Report the rows.
3. **The line's subject on a remount**: the subject's part is made per `ToolbarLine` mount and reads its theme element a
   microtask late, so its first widths are measured without the theme's tokens. Make the first measure read the
   theme's tokens (measure where it is attached, or once attached); a jsdom test of a remount's first fit.
4. **Two drags the novice could not reproduce**, checked by stepped pointer paths in jsdom (the dock drag's test
   helpers): in Shell/Placements KeptReplace, a pane dragged by its header to the content's centre must not vanish (it
   goes where the compass says, or nothing happens on a release over no target); in DragByHandle, a handle dragged onto
   the compass shows its targets and a release places the view. Real: fix with a test; not real: the test stands and
   the report says so.

Look (the fold-back's B1): name the stories you changed; the orchestrator looks before the merge.
