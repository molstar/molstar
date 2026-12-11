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

- From FIXES' review: the band cap's fast path still reads `viewIdOf` per open band per write (a string per write for
  an instance ref, `id#key`): one perf row with an instance-ref band; the subject's part rebuilt on a line's remount
  (its theme element read a microtask late).
- A shell state for a stage's slot insets (`contentInsets` less the stage's own chrome): every stage under `over`
  needs it, and the stories merged it by hand (`stageInsets` in `placements.tsx`): an API the design does not name, for
  the authors.
- From the novice pass, not reproduced: a kept replace's pane vanishing on a drag to the centre (an instant drag); a
  drag by handle to the compass (an instant drag sees no target); the summary story's narrow cut read as "ite." (not
  reproduced by the orchestrator).
- From the novice pass (components), for the authors: an empty group without `aria-expanded` (a reader cannot tell it
  opens); a keyboard move said only by the focus on the moved row (no "moved"); the table's empty row out of the
  arrows' reach; the params' vector fields named by tip only; the legend story's State segment changing the question
  only; the command menu story's sample values ("Archive Archive").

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
