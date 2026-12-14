## UI: commands, fields and the stage's bottom row

- Commands: `listed: false` keeps one out of the command menu (its key, `run` and Help stay); `repeats: true` runs one
  again while its key is held, a run at a time.
- `NumberField`: `placeholder` (a default or a word while it is empty); `onClear` says what emptying it means, without it
  the old value comes back. `ParamsForm`: `clearToDefault`, an emptied number goes back to its default.
- `Select`: `openGroups`, the named groups open at first; `placement` (`over`, `below`, `inline`) in place of `over`. A
  long list below its field opens at its current option and keeps its side while its search narrows it.
- `Row`: an app's own rows on the generated rows' columns, a `note` under the value that describes the controls.
- Tree: its row and its scroll stay when a menu or a popup gives the focus back.
- Status: `post(…, { ms })`, a message's own time; a message cut on its line is whole on hover.
- Stage: in a narrow bottom row the chips give way first, never under a readable width, then the status takes a row of
  its own; the corner's toolbar is never covered. The slots no longer cut the shadows of their blocks.
- Toolbar: a button whose caption is empty is square; a badge sits inside the button's corner at every height.
