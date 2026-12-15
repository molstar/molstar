## UI: the stage's card, idle, tools and pane labels

- Stage: `StageCard`, a card under the toolbar line in the lead corner, folding and closing, its width a share of the
  stage within bounds, its long text scrolling above the bottom row; `StageBlock`, the line's block as a part.
- Stage: an idle state, all chrome fading at once while the app allows it (`StageModel.setMayIdle`); a move, a key, the
  focus, an open menu or a message with an action keep it awake, and a touch that wakes it presses nothing.
- Stage: tools claim presses on the canvas (`StageTool`), so a drawing tool's drag never turns the camera; Space held
  over the canvas hands it back, Escape cancels.
- Toolbar line: a tool's own menu, and a subject (the path of what a tool acts on). Its `idleHideMs` is gone.
- Shell: `PaneLabel`, a split pane's label with its own menu; a double click fills the area, another brings the panes
  back; only the active pane shows its toolbar.
- Drag to reorder: along x, a strip of cards.
- `Button`: `aria-haspopup`.
