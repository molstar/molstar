# Interaction

The canvas's interaction helper (`canvas3d/helper/interaction-events.ts`): pointer input turned into hover, drag and
click events with the loci under the pointer, so a host reacts to what is pointed at without picking itself.

## 1. Picks

- **Hover**: on a move (throttled to `maxFps`), an asynchronous identify (`asyncIdentify`); its result emitted as a
  hover event when read. Why: a synchronous read each move stalls the frame.
- **Click**: a synchronous identify where the pick helper reads synchronously (WebGL), else the asynchronous one
  awaited, then the click event.
- **An asynchronous read is given up, but later each time**: after `maxAsyncReadLag` frames the pick is drawn and read
  again (a lost read must not hang the pick), that lag doubled every time one is given up, and twice what the last read
  took once one came back (`PickBuffers`). Why: at a fixed lag a GPU slower than it (about 100 ms) never had a pick
  back, and every try queued another draw before the next.
- **The events carry what the pick found**: `current` (the loci), `position`, and `pickingId`, the id the loci was made
  from (absent where nothing was picked). Why: a host with its own reading of ids needs no second pick.
- **Picks optional** (`interaction.picking`, `'on'` by default): `'off'`, a move or a click runs no identify, and the
  hover and click events still fire, with an empty loci and no position or id; a hover pick under way when picks turn
  off is dropped, and the last pick's loci, position and id are forgotten (a modifier's hover or a drag would emit them
  again). Why: a host that picks its own way would pay twice, and a click's synchronous read stalls the frame; the
  events still give the pointer's page position and buttons.
- **A pick reads at the ratio its targets were sized at**: `PickPass.pickRatio` is the pick pixels per drawing buffer
  pixel its targets were last sized at (`setSize`, `setPickScale`), not one from the live pixel ratio; the pick helper
  follows it in `prepare`. Why: a pixel ratio changes before the canvas resizes the pick targets, and a pick between
  read a rectangle past them (510 × 425 from a 350 × 213 target; on WebGPU an invalid command buffer). The targets are
  sized wherever the viewport is taken from the drawing buffer (`updateViewport`), props between a resize and its frame
  included. A pick takes the viewport again where the drawing buffer's size is another (`syncPickSize`): another canvas
  of the context may have sized the targets they share.
- **A pick's lines, points and gizmos follow the scale the view is shown at**, its targets, its padding and the
  pointer's do not (`canvas.md` §4). Why: what is picked is what is drawn, and the pointer is as large at any scale.
