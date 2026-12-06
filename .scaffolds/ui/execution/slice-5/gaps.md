# Gaps: decided by the loop while the authors were away (2026-12-07, overnight)

The authors: "let's run this as an overnight run all the way towards finalize (dont merge foldback without my approval
and i will also review in the morning)". Each line: what a gate would have asked, what the loop did (as recommended),
where. Nothing here is final until the authors read it.

## Deferred, not decided

- The words design (GATE 1): a public API change no design agreed yet (icons, placeholders, labels leaving
  `@molstar/ui`); drafted (`drafts/domain-words.md`), not agreed; MOVES waits for the authors.
- GATE 2's use by the authors: deferred, not passed; the orchestrator's look and FIXES run, the authors' look in the
  morning.
- The fold-back: drafted, not merged.

## Decided as recommended
- ADOPT's marked views (Gate 0 question 5 named the mark, not the views): the log on a warning or error, the snapshots
  on one added from elsewhere, the state tree on a failed cell; never on the person's own change in that view
  (`briefs/adopt.md`).
- PASSES' inventory found Struct\*'s page canvas composing no effects or optional passes since origin/master's merge
  (nothing drawn of occlusion, outline, bloom, antialiasing, …; the headless host draws them): restored in PASSES as an
  app keeping its behaviour (item 1), not asked.
- Deferred to the authors: the screen-effects extension's effects and shader backgrounds in Struct\* (a generic effects
  look section and two app dependencies; origin/master's changelog says Struct\* shows shader backgrounds, not true on
  this branch).
- NAMES' key-caption exception (a control showing only a key it lists in `aria-keyshortcuts`, the rail's "Ctrl+K"):
  kept, as styles § 10 decided before; the alternative a name like "Search commands, Ctrl+K".
- GRAMMAR, a stale anchor: the anchor is forgotten when the selection changes from outside the list (the canvas, a
  command); Shift+↑↓ then starts from the focused row. M2 said only "the anchor kept".
- GRAMMAR: Shift+Home and Shift+End stay moves (M2 names no range to the ends); a question for the authors.
- M2 amended: a held Shift+↑↓ steps a row a repeat; "never a key repeat" scoped to Mod+A and Escape
  (`design/menus-and-selection.md`).
- GRAMMAR: a `VirtualList` with a selection gets one Tab stop (the last selected row, else the first), as M2 says.
