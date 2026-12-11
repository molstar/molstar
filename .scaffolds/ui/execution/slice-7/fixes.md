# Fixes: slice-7's small findings

## Open

From the authors' GATE 2 answer (2026-12-11, "As recommended"):

- The line's subject is the design's plain prop (`ToolbarLine.subject?: LineSubject`), not a `lineSubject(...)` call;
  the stage view stays under its 236 kB bound.
- `shell/shell-model.ts` (828 lines) and `stage/toolbar-line.tsx` (815 lines) split, each by what changes together.
- A submenu built when it opens is a typed part of the menu (`items` as a function), not a `Proxy` over an array (the
  tree's Move to…): the orchestrator's recommendation, agreed with the smaller questions.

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

## Fixed
