# MARKS: a layer's colors and marks once, on the store

A layer of the store (one representation) is drawn by several objects: a kind, merge key and near level each, ten for
the full cell. Each object's render item uploaded its own copy of the store's layers: markers, overpaint and the like,
colors by particle. 440 MB of markers alone for the cell, nothing marked.

## The design

- **The objects have the same cells already** (`MergedInstanceSource.layers`, one map a store): what was missing is that
  the render items upload them once. The map is declared (`SharedLayers`), its pages held once a context and counted by
  their items (`gl/webgpu/layer-pages.ts`, moved out of `render-item.ts`).
- **An item binds two sets of pages**: its own from the first binding on, the shared ones from the last down. Why so: an
  item's layout stays what it was where nothing is shared, and neither set's size moves the other.
- **No notice as a layer moves**: its cell is a value of every object, so all are updated and record their draws again.
  Tried with one: the test passed without it.
- **The markers are made as something is marked** (`makeMarkers`), a texel until then. Why: the most of what was left,
  a byte a slot on the CPU and the GPU, for scenes nothing is marked in.
- Not across a list's layers: a mark may be one representation's alone. Off the store the marks are 90 MB in all: left
  then, made as something is marked since (`marks-off-store.md`).

## Measured

The full cell on the store, whole (MB), before / after: at rest 4,283 / 3,831, the peak while loading 4,805 / 4,353, the
page's arrays 2,532 / 2,400. With a molecule highlighted 4,318 / 3,999. So under the 4 GB of question 1 either way.

The first highlight takes 262 ms (249 before), later ones 22: that stall and the 360 MB of arrays that come with it were
there before.

No slower: with LARGE, ms a frame, close / whole, both builds in turn on one machine, the undisturbed runs:

| Pack         | on the store, before | after      | off it, before | after       |
| ------------ | -------------------- | ---------- | -------------- | ----------- |
| full cell    | 9.0 / 16.6           | 9.0 / 16.8 | 15.0 / 17.1    | 15.1 / 17.1 |
| `MG_1184`    | 7.8 / 3.0            | 7.8 / 3.0  | 7.4 / 3.2      | 7.5 / 3.1   |
| `isg_mature` | 22.2 / 1.9           | 22.2 / 2.0 | 24.5 / 1.8     | 24.4 / 1.8  |

## Review

Nothing a real scene shows. Left, each past a limit the store's poses meet first (one binding holds them, 32 B a slot):

- Layers that fill three bindings and a little: with an own layer they need five, the object is not drawn.
- Shared layers of two bindings: a surface drawn by class binds nine storage buffers, not eight.
- A layer no object reads any more is still held (colors by particle, after coloring by target in place): not reached,
  the representation makes a new store there.
