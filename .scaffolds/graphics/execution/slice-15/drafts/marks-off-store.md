# Marks made as something is marked, off the store

The account (`memory-account.md`) found 90 MB on the GPU and 87 in the page for marks of a cell nothing is marked in.
The store has made its own at the first mark since `shared-marks.md`; now the merged objects do too (`marking.md` §1).

## The design

- **An object's marks are zeros all share** until `Visual.mark`, the one place that writes them, gives it its own.
- **A merged object holds one element** until a member has its own, then every member's part. The uniform stands for the
  layer meanwhile, as on the store.
- **Not the marked members' parts alone.** A copy's mark is found by its number in the merged object: another place for
  it is a lookup more in every shader of both backends, for what a highlight brings back (below).
- **The layers' bindings are chosen as if the marks were there** (`DataArray.expected`): else an object near the limit
  of a binding gets another program at its first highlight and is missing while that compiles.

## Measured

The full cell off the store, whole (MB), before / after: 2,705 / 2,615 on the GPU, 1,405 / 1,328 in the page. The slab
1,199 / 1,195, `MG_1184` 409 / 409: their marks are in pages of 32 MB shared with other layers.

With highlights, close up then whole, GPU and page: one molecule highlighted 3,086 + 1,821 / 3,068 + 1,739; every
seventh selected 2,929 + 1,886 / 2,961 + 1,896. So the first highlight takes back most of the GPU's part (the objects it
touches), and all marked holds 32 MB more than before: a shared page left with gaps by the layers that grew.

The first highlight takes about 100 ms, before 68 (six runs each), once; later ones 20 as before. Frames 14.8 close and
16.8 whole, as before. The pictures of a hover, a selection, all, and none are the same pixels, on the store too.

## Review

One, by another reader; nothing drawn wrong found. Taken: a test that wrote into the shared zeros (every later test file
of its worker read them), the zeros let go with their last reader, the bindings above, wording. Known: the zeros grow by
doubling, so an object alone can hold up to twice its bytes in the page until it is marked or removed.

Two tests failed beside the full runs, neither by this: `examples/struct-panel` `start.test.ts` waits a second for what
takes 0.6 alone and up to 2.3 on a loaded machine; `webgpu-prepare-representation` expects compiles still running once a
structure is loaded (alone 5 of 5 pass).
