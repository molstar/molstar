# Fixes: slice-2's small findings

## Open

From the novice pass (2026-12-06), each reproduced by the orchestrator in the pane or placed as not reproduced:

- **The toolbar line story: Escape does not end the tool** though its hint says "Esc Done" (reproduced: Pen stays on
  after a click on the scene and Escape). The story's controls through the real keymap (B6). **FIXES-2.**
- **A right band switched to push draws blank** (Shell/Bands › Edges, reproduced: the colour bar's band at 1400–1440
  full height shows nothing). **FIXES-2.**
- **A cut chip at 360 px shows no whole text on hover** (Stage/Slots › Narrow; D6: whole on hover). To verify and fix.
  **FIXES-2.**
- **The narrow line's ⋯ and View menus: rows read as disabled** (Stage/ToolbarLine at 500 px). To verify and fix.
  **FIXES-2.**
- **A choice menu opens with the focus on its first row, not the checked one** (the placement item's menu). **FIXES-2.**

## Carried

- Escape on a view over the content before anything in the shell has the focus (the novice pass): slice-3's
  Escape ladder (keys K2).
- Followups (not this package's, or accepted): Struct\*'s Home card fading in over seconds (its authors); the sequence
  band's fold covers the ruler's last label on hover (accepted: one number, `endInset`).

- A band dragged by its title: to slice-3, with the drag's other sources (GATE 2).
- Struct\*'s order rules beside the shell's (no rest marker drops the rest; an id twice taken once; an unknown
  override refused): kept, a test each (GATE 2).

## Fixed

- A view's toolbar item never presses into nothing; the crowded rule folds the column opened last, a narrower
  width's fold the shell's (FIXES, `6e4348c12`).
- The stage's lead a column of lines (CHROME's fix, D6 gains it at GATE 2).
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
