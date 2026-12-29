# slice-22: a faster cull for a list's layers

## Asked

- "Isn't shared culling open too?"; "Slow view"; "Maybe it is because the store can cull sometimes more efficiently?"
- "Measure"; "What defines a group? Do groups exist today?"; "Would off store groups be created on the gpu?"; "Ok. And
  we could still share groups among layers if needed, right?"
- "Commit, then make the CPU step cheaper".

## Decided

- Not one cull for a list's layers, as planned: the figures gave it 1 ms at most, and it ties the layers' ranges and
  levels together. `particle-store.md` §2, `design/levels-of-detail.md`.
- Copies are looked at by group, on the store and off it, by the view and the layer's distances. Off the store from some
  3 million copies an object, each layer its own spheres; a layer could still read another's where they are alike.
- A list's cartoons are culled on the GPU at any count. `particle-store.md` §2.

## Delivered

Frames of the full yeast cell with Automatic Detail, ms, before and after: off the store 13.5 to 8.5 close up, 16.0 to
10.1 whole; on it 11.8 to 9.5 whole, close up not told apart.

| What | Commits | Verified by |
|---|---|---|
| Cartoons culled on the GPU at any count | `f40599408` | `isg_mature` from inside off the store, 400 Å 24 to 16 ms; a review |
| Copies looked at by group, both paths | `71f44fc3c` | the same copies in the first frames after a jump; the culling tests run twice, by groups too; a review |
| The store's prediction in one loop | `9ad708eea` | CPU time a frame of the cell 5.5 to 2.9 ms; 400 random views against the rules before; a review |
| Small spheres of a list placed smaller | `b45a25ab4` | a test that lost them all; a review, 200,000 random members against a model of the kernel |
| A member's last stage kept | `9ad708eea`, `a99e808fd` | a test at none, one and two levels |

All tests, and the pictures of seven profiles, ran once at the end; the author looked at four packs on both paths.

## Cost

39 files outside the scaffold, 1,941 lines added and 623 deleted. Off the store the cell takes 33 MB more. Hours were
not counted.

## Learned

- The figures came before the design and turned it: a group test in place of a shared cull, of which nothing was built.
- The store's CPU time was reported as what a frame waits for; halved, the frame was as long. It waits for the GPU and
  the browser's own process.
- The CPU and the kernel each decided which spheres are small, by two rules: neither drew some.
- The fold-back: merged, its two rules (the author: "Add both and commit").

## Left open

- `isg_mature` close up, 3 ms slower off the store than on it, as before the work: not explained.
- Four older faults of the store's cull, none reached in the viewer as it is; a test that compares the prediction with
  the kernel. `packages/graphics/TODO.md` has these.
- Nothing is pushed.
