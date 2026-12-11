# slice-7: what a dense app composes (2026-12-11)

## Asked

- The coordinating session's needs, stated generically: a dense app's toolbar line, placements, bands, tabs, a bounded
  table, a zoomable drawing, timeline rows, a tree's move, the small parts; `formatCount` in core.
- Gate 0: eleven questions, "as recommended"; the re-plan's two answers (2026-12-11).
- GATE 2: "As recommended" (nine answers, `execution/slice-7/fixes.md`, Done); the stage view's bound under 236 kB.
- The authors' look after GATE 2: "the UI looks cut off. and the middle toolbar style sucks"; the words "larger font
  than elsewhere"; the clocks' "layout and vertical alignment", "the overflows", "the spacing"; the lanes "toggleable
  by a button next to the 1x"; the meters' "proper vertical alignment".
- "the foldback ok"; the carried items: "group these into 2 lanes and do them here"; the close: "yes, merge and close
  it".

## Decided

- Gate 0 and GATE 2 as recommended: over and in place as drops opt-in per view (`placements.drop: 'stage'`); a docked
  home follows the person's last move; an undo of a return from over or in place does not restore the placement
  (documented); `record` saves no step during a run, undo or redo; `viewMenuBelow` for items without a priority; the
  line's subject a plain `subject` prop; a band back by an undo the newest opened; `shell-model.ts` and
  `toolbar-line.tsx` split.
- `formatCount` in core's `util/number.ts`; `packages/ui/package.json`'s built entries the orchestrator's.
- The stage view's bound raised 225 → 236 kB for the line's parts, then lowered to 210 kB (199.4 kB) once core's color
  barrel was found in it.
- A timeline row's lanes shown or hidden by a button after the speed (`lanesShown`); `MeterList` for stacked meters.
- The carried items' designs: a stage's slot insets (`ShellModel.stageInsets`, shell D1); an empty group a group
  (C22); a keyboard move said (C19); the table's empty line reachable (C16); a vector's axes in its fields (C26).
- The fold-back's B1–B4 merged into `_method/` and the instance's AGENTS.

## Delivered

| Lane | What | Commits | Verified by |
|---|---|---|---|
| COUNT | the status line's counts through `formatCount` | `22c7be2a0` | review |
| STAGE | an over card and its item, a kept replace, `contentInsets`, a grid, marks, sizes by side | `36513d00b` | review |
| STRIPS | a cap per edge, a band's header, `order` as a state, contributions that come and go | `1997ae4ed` | review |
| LINE | the line by item priority, the activity, tool groups, the subject, the middle cut | `9377e32e0` | review |
| TABS, ZOOM, TABLE | `TabStrip`; `zoomModel` and `ZoomView`; `Table` | `149e55223`, `c9b4fd01b`, `a22004fb6` | review |
| SMALL | an empty-openable row, a meter's mark, legend counts, `SwitchRow` typed, a clock glyph | `d3088068c` | review |
| DOCK | a view's handle, over and in place as drops, a first placement, a docked home | `4fce424c3` | review |
| TIMELINE | marks, lanes, a format by state, the host's columns | `ba7195013` | review |
| MOVE | a tree's move by drag and keys, a toggle column painted, `filterTree` | `0a29f7daa` | review |
| FIXES | GATE 2's answers; the two splits; a submenu built when it opens; the band cap 0 B | `6c3f9c7fa` | review |
| the authors' look | the line's middle block and words; the clocks on one line, the lanes' button; `MeterList` | `aeedcbd80`, `74ba7dee1`, `941ad9c8f`, `bdd6d49ad` | the authors, a visible pane |
| SHELL | `stageInsets`; `viewIdOf` allocation-free; the line measured once in the page; the stories' drags tested | `d784c1b22` | review, the look |
| PARTS | an empty group a group; a move said; the table's empty line; a vector's axes; stories | `cdd0a1650` | review, the look |

On the merged tree: quick lane 11 809, medium 1104, perf 34, the browser tier 21, `tsc -b`, lint, format, styles,
the stories' types, build, the workspace and the method's checks green. Sizes: headless models 219.4 kB (220; 218.7 at
the start), commands alone 191.9 kB (193; 191.4), the shell view 282.8 kB (291; 274.1), the stage view 199.6 kB (210;
214.8).

## Learned

- Every look bug passed its review and jsdom and was found after GATE 2: B1, a drawn lane looked at before its merge
  as an app composes it, merged.
- A size raise asked before its entry's contributors were read (36.8 kB of a barrel import): B2, merged.
- Three lanes' full test runs nearly exhausted the machine's memory: B3, lanes bounded by memory, merged.
- Three of the novice's drag findings were its tools' (an instant drag, a hidden pane's frames): B4, merged.
- A clean merge can break a type in a file neither side touched together (a story on the old legend API): the
  orchestrator's checks after each merge caught it.

Fold-back: proposed (foldback.md)

## Left open

- `PD.Vec3` has no axis names, so a vector's fields always show x, y, z: naming them is core's API, for the authors.
- Each open band costs about 96 B a splitter frame (`FreeRect`'s band reads, `besideIfBands`): a perf follow-up.
- The shell view grew 8.7 kB against its +5 kB budget (its bound 291 holds).

## Self-check

- Claim: B1–B4 make the loop truer to what was built. Integrated: the look before the merge, a raise read first,
  memory as a bound, the novice's drags reproduced. Standing tension: the authors' look stays the net for what no
  story composes.
