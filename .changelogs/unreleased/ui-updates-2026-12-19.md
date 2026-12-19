## UI: the stage

- A stage tool's claim is told each move with its time and every position the pointer passed through since the last
  move (`StageMove`: `time`, `samples`): the browser's coalesced samples, and with the first move the ones inside the
  click's slop, so a painting or lasso tool lands a frame's samples as one batch
