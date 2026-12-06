# Fixes: slice-2's small findings

## Open

- **The stage's lead stacks its items** (CHROME's review): D6 makes `lead` one line; Struct\*'s viewer gives it a
  column (its story bar, frames bar and corner parts), so the lead stacks its items, each one line that cuts.
  **GATE 2**: keep the column, or Struct\* moves its parts.
- **A band dragged by its title** (the bands mock had it; BANDS built no drag source): **GATE 2**, or slice-3.
- **Three side columns at 800 px** (CARRIED): the content falls under `MinMainSize` when more columns are open than
  their least sizes leave room for (`normalize` bakes in `MinGroupSize`). **GATE 2**: fold a column past the least, or
  accept.
- **Struct\*'s order rules differ from the shell's** (STRUCT): an order list without the rest marker (the shell puts
  the rest last, Struct\* drops it), an id listed twice (refused, taken once), an override of an unknown id (ignored,
  refused); Struct\*'s kept, a test each. **GATE 2**: one rule, or two.

- **A view's toolbar item does nothing when its default placement is refused** (the orchestrator's play of
  Shell/Placements at GATE 2): Properties refuses `beside`, and `lastOf` falls back to `beside`, so a press is a silent
  refusal. The press takes the view's first placement it allows (else says the reason). **FIXES.**

## Fixed

- Strong labels back at 600 (sections' headers, the action), titles and tabs at 500 (`--msui-weight-title`; slice-1's
  `f642051b3` had lowered every strong label); `.msui-muted` defined (used by ten callers, never defined): the
  authors at GATE 2's look.
- Struct\*'s sequence band pushes the canvas (the authors: "before it took normal space ... in this case it should be
  taking space"; `over` let a structure's default zoom go behind it); GATE 2's question 3 answered.
- A band's end chrome trimmed (the authors at GATE 2's look): no title; Fold only its button (out of the menu); ⋯
  only while its menu has rows; placed by the view's `band.end` (Struct\*'s sequence band in the ruler's well). The folded
  button 24 px, its ring inside its box, the stage's top-right column given shadow room (it cut the ring).
- Layouts marks the current layout; a window's keyboard step and hint; narrow widths' tabs; dark colours (CARRIED,
  `28ecac5a8`).
- The `stage-*` rows folded into Move to (PLACEMENTS, `cf61f2432`).
- In `over`, panes beside the content inside the free rectangle (PLACEMENTS, `cf61f2432`).
