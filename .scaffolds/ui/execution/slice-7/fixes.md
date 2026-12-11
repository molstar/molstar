# Fixes: slice-7's small findings

## Open

## Done

From the authors' GATE 2 answer, kept as built:

- Over and in place as drops, opt-in per view (`placements.drop: 'stage'`).
- A docked home follows the person's last move.
- Undoing a return from over or in place does not restore the placement (documented).
- `record` saves no step while a run, undo or redo is in progress.
- `viewMenuBelow` only for view items without a priority.
- A band back by an undo counts as the newest opened (the cap's order).
- The smaller questions, as the orchestrator recommended: tabs (a disabled tab reached by the arrows, its reason in its
  tip; no vertical strip until a part needs one; the panel a tab stop), the table ("First N of M" short with the exact
  in its tip; its defaults; a column sortable by its `sort` or the caller's; `SelectionPort`), the zoom (`model` given
  when the drawing reads the transform; the transform a state), the timeline (tick, dot, diamond; lanes of spans and
  instants; a counted row's units frames), the params (a wide form's rows wrap by `data-wide`).

## Carried

- `PD.Vec3` has no axis names, so a vector's fields always show x, y, z (`labels.axis`): naming them is core's API, for
  the authors.
- The ~96 B a splitter frame while any band is open (`FreeRect`'s band reads, `besideIfBands`): a perf follow-up.

## Fixed

- The line's subject a plain prop (`7ffafb259`); `shell-model.ts` 828 → 712 lines (`shell-region.ts`), `toolbar-line.tsx`
  815 → 528 lines (`toolbar-line-types.ts`, `toolbar-line-parts.ts`), pure moves (`1fc488763`, `81b4f8cfa`); a submenu
  built when it opens, typed (`3b7ecb041`; `submenuRows` exported, `2d099f745`); the band cap 0 B on an unchanged write
  (`57aac62bb`: the splitter frame back to 4,937 B). Merged `6c3f9c7fa`, reviewed: no confirmed bug.
- From the authors' look (2026-12-11): the line's options block fits its subject's icon form, its ⋯ no block of its own,
  a rule between the subject and the fields (`aeedcbd80`); the line's selection words at a toolbar's type
  (`SelectionSummary` `size: 'sm'`) and whole in a box exactly their width (`74ba7dee1`).
- From the measurements: the stage view 236.2 → 199.4 kB, the canvas ink on core's `Color` module, not the barrel; its
  bound 210 kB (`412c43089`).
- From the novice pass: the selection's ⋯ opens a menu in the stories (`2b4267c19`); a placements stage's slots inside
  the content's clear rectangle (`e5900c7b0`); a band header's Add a row a button (`b9faa9996`); the zoom view fills its
  host's box (`1caeafc6a`); the empty row's Group opens onto rows (`65e4eb1ba`).
- From the authors' look at the clocks and the meters (2026-12-11): a row on the host's columns one line, its play at
  the controls' centre, lanes shown or hidden by a button after the speed (`lanesShown`), a lane without a fold keeping
  the fold's room (`941ad9c8f`); a meter's mark readable on the fill (`afa1c627b`); `MeterList`, meters on shared
  columns (`bdd6d49ad`).
- From the measurements: the tree move's edge scroll in Chromium (`95dcab107`).
- The carried items, by the authors' word ("group these into 2 lanes and do them here", 2026-12-11): SHELL (merged
  `d784c1b22`): `ShellModel.stageInsets`, the stories' hand merge gone; `viewIdOf` allocation-free for instance
  refs (an instance band's splitter frame 5,105 → 5,033 B, the plain band's); the line measures nothing before it is
  in the page, a host appending it later included; the two drags reproduced by stepped paths, not real. PARTS (merged
  `cdd0a1650`): an empty group a group; a keyboard move said once it lands where it was moved; the table's empty line
  the grid's one row; a vector's axes in its fields, room measured; the legend and command menu stories. The summary's
  "ite.": a hidden pane's frame lag (the cut is set once a frame; settled, every cut fits its box).
