# Lane STAGE: over and in place of the content, insets, the grid, marks, sizes by side, a press's focus

**Model**: strong. Branch `ui7/stage`. Beside you: LINE (`stage/toolbar-line*`, `status/`, `components/cut-text/`,
`styles/measure.ts`), STRIPS (`shell/bands.ts`, `shell/band-view.tsx`, `shell/view-registry.ts`), COUNT (core). STRIPS
also adds members to `shell/shell-model.ts` and `shell/shell-types.ts`: put yours in blocks of their own (new members
after the existing ones of an interface, a comment line before them) so the orchestrator's merge is clean.

**Why**: shell design D1's "The content share's insets", D4's bullets from "An over view without a frame" to "A
placed view's size by side", D6's "A marks layer" and "A press keeps the key context".

**Read first**: `.scaffolds/ui/design/shell.md` D1, D4, D6; `shell/_spec/README.md` § 2.1; `stage/_spec/README.md` § 2;
the code: `shell/region-view.tsx` (`OverHost`, `KeptFrame`), `shell/placement-items.ts`, `shell/placements.ts`,
`shell/free-rect.ts`, `shell/pane-state.ts` (`paneInsets`), `shell/layout-ops.ts` (`arrangeGrid`),
`shell/region-sizing.ts`, `stage/stage.tsx` (slots, the canvas box's focus), `shell/_stories/placements.tsx`.

**You own**: `shell/region-view.tsx`, `shell/placement-items.ts`, `shell/placements.ts`, `shell/free-rect.ts`,
`shell/layout-ops.ts`, `shell/region-sizing.ts`, `shell/pane-state.ts`, `stage/stage.tsx` and its css, your members
in `shell-model.ts`/`shell-types.ts`/`shell/labels`, their tests and stories; shell spec § 2.1 and stage spec § 2.

**Items**, a commit each (pinning tests first: Struct\*'s placements, its maximize and its grid under `beside`):

1. **`placements.overFrame: 'card'`**: the body on a raised card (the surface, its line and shadow), no header and
   no ✕, centred in the content's rectangle clear of the line and the status row (`contentInsets`), at most
   `placements.cardMax` (default 960 × 640 px), the content dimmed to 60 % behind it; Escape removes it; focus after
   Escape tested.
2. **`overItem(shell, labels?)`**: one toolbar item for the over view (none without), icon and title, its menu the
   placements by `placementRows` then the view's own rows, a trailing ✕ placing it off (`ShellLabels.closeOver`).
3. **`placements.replaceKeeps: 'chrome'`**: the view in the content's share over its ground, the stage's line, status
   row and bands kept (a DOM test), the content pane not maximized; Escape and `off` give it back. Struct\*'s maximize
   unchanged (its tests).
4. **`ShellModel.contentInsets`**: one `StageInsets` state, including the stage's line and status row heights (the
   stage gives them: `ShellModel.setChrome({ top, bottom })` or the shape you find fits; say which); tests under
   `beside`, `over`, a maximize and a kept replace; the placements story takes it instead of its hand merge.
5. **The grid**: `arrangeGrid` even over the free rectangle under `over` (a test of a 2 × 2's cells, the fault shown on
   the parent); `grid(refs, '2x1' | '1x2' | '2x2')` in one call and one undo step, the content first.
6. **`Stage.marks`**: a slot over the canvas, under every chrome slot, the stage's insets applied, `pointer-events:
   none` except under `data-msui-hit`.
7. **`region.size` by side and by share** (`RegionSize | Partial<Record<StageSide, RegionSize>>`, `RegionSize` a px
   number or a share string `'40%'` of the free rectangle along that side).
8. **A press keeps the key context**: a press on the canvas focuses the canvas's group when `canvasLabel` names it; a
   press elsewhere leaves the focus.
9. **Spec and stories**: shell spec § 2.1 bold leads "The content share's insets" and "An over view as a card"
   (with the item, the kept replace, the grid, the size by side as further leads or bullets there), stage spec § 2 bold
   lead "A marks layer" (and the press); stories under `Shell/Placements` (an over card with its line item, a kept
   replace with the line and two bands, a 2 × 2 grid under `over`, docking toggled showing `contentInsets`) and a
   `Stage/Marks` story.

**Budget**: the shell view at most +5 kB together with STRIPS (274.1 kB at the start, bound 291): yours about +3 kB; the
stage view's share of `marks` and the press under +0.5 kB.

**Checks**: also `pnpm test:medium` (Struct\*'s viewer keeps its placements and grid under `beside`).
