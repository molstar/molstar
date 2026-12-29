# The WebGPU backend

## 1. What an item draws changes at its update

- **A render item's data is written by `update`: its vertices and instances with its indices, counts and layers.** A
  draw between its cells changing and its update draws what it was, whole. Written at the draw, new vertices are drawn
  by old triangles, and new transforms by an old count.
- **A vertex buffer is made by the first draw that binds it**, so a variant never drawn has none. An item whose cells
  are ahead of its update is not drawn where a buffer is missing: the indices are of other vertices.
- **Culled lists wait for the update too** (`createRenderable`, both backends): lists of a new grid or count over the
  old buffers draw past them, and a device drops the whole submission for one such draw. Meanwhile the object is drawn
  whole, or by its last lists where only lists draw it (level ranges, expanded poses).
- **A range that recorded, unsubmitted draws read is not written in place: the data moves to another range.** Queue
  writes run before the submission, so those draws would read the new data.

## 2. Recordings

- **An item invalidates the recordings it is drawn in** (`RecordingToken`) where what they bind or hold changes: a range
  moved, a count, a program, a texture. The draw list's own check compares versions of the cells, and a draw before the
  update has already seen those.
- **Layers several items read tell each of them** (`LayerPages.placement`): the update of one of the items moves them,
  the others compare the place with the one they last bound. Why: held once, no cell of theirs says that they moved.
- **Data written in place invalidates nothing**: the recording replays with it, and hovers and animations stay cheap.
- **Nothing is recorded where a device's bundles forget their dynamic offsets after a draw** (`testBundleDraws`, probed;
  drawn directly until known). Why: Safari up to 27.2 does, and drew nothing right once a view came to rest.
- `recordRenderBundle`'s caller has no token: it replays its bundle only while no item in it is updated.

## 3. The canvas's image, kept

- **A submission saves the canvas (`setPreserveDrawingBuffer`) only if its own commands draw into the canvas's current
  texture**: passes, clears, a host's draw, a wrapped target. That texture expires with its task, and a submission
  naming an expired one is dropped whole. A timer can't tell: it may run after the next frame's commands.
