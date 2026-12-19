## UI: the stage

- A stage tool's claim is told each move with its time and every position the pointer passed through since the last move
  (`StageMove`: `time`, `samples`): the browser's coalesced samples, and with the first move the ones inside the click's
  slop, so a painting or lasso tool lands a frame's samples as one batch

## UI: the shell

- A rest is its group's own: an app's `rest` of a side column's head folds that group alone and the groups under it stay
  open (the left head to its header, the right head to the rail); the person's fold of a head still folds the column,
  and a column with nothing open still folds whole. The crowded rule's fold is the shell's own (`GroupFold.by`
  `'shell'`), never saved and never unfolded by an app's `wake`
