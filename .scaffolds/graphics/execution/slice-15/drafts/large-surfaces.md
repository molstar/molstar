# LARGE: a surface too large for a batch, in bricks

The Gaussian surface of the full cell's largest target (1,250 x 1,250 x 531 Å, 1.7 M atoms, at 2 Å) was made over its
whole grid: a texture of 861 MB and four scratch buffers of 487 each, 2.8 GB for a few seconds, on both paths.

## The design

- **The batch's way for one unit** (`computeLarge`): the 8³ bricks its atoms touch, no new kernel. Large is what a batch
  could not hold (`GaussianSurfaceBatchLimits.slots`, 8.4 M cells): about 200 MB of the dense way.
- **Its bricks counted first** (`countGaussianDensityBricks`: the marking pass and a readback). Why not estimated, as a
  batch's next time: too few is a surface with holes till it is made again.
- **Whole structures and both wireframes too**: they give their atoms and grid (`layout`) as a unit does.
- The dense way stays for smaller ones alone (nothing read back first) and where a binding can't hold the bricks.
- **One description of a surface for both ways**: `layout` gives its atoms and grid, and that grid says which way it is
  made. The functions that laid out the atoms again for the dense way are gone.

## Measured

A zoom to that target, the peak (MB), before / after: off the store 6,497 / 4,037, on it 8,164 / 5,194 (605 of it by
MARKS). The surface itself 2,809 / 414. The pictures: 8 of 1.2 M pixels over 32 levels off.

Its time, alone, median of 6 (ms), whole grid / bricks. The atoms gathered on the CPU: a pack's are read on the GPU.

| Surface                          | whole | bricks |
| -------------------------------- | ----- | ------ |
| compact, 100,000 atoms at 0.5 Å  | 8     | 12     |
| compact, 100,000 atoms at 0.35 Å | 20    | 22     |
| compact, 1 M atoms at 1 Å        | 27    | 44     |
| a shell, 950,000 atoms at 1 Å    | 30    | 42     |

Slower for those whose atoms touch most of the grid: the count's readback, the atoms stacked and uploaded twice. Left
so: off the frame, and not the size of anything animated.

## Review

One, independent: no wrong surface, hang or missing kernel. Its findings:

1. Large was first asked of the bounding sphere, without the grid's margin: compact units of up to 200 Å at 1 Å stayed
   dense, up to 573 MB. Fixed: asked of the grid itself.
2. A long or flat unit had its atoms laid out twice, for the question and for the dense way. Fixed with 1.
3. An extraction no longer wanted was still counted. Fixed: asked before too.
4. Left, the design's cost: large surfaces are made one after another, a readback each, and one can fail in its count
   (a lost device) where the dense way read nothing back.

A test for each of 1 to 3, failing without its fix. An older fault to `packages/graphics/TODO.md` ("Vertex arenas"): a
surface destroyed while its update waits. Large surfaces made alone wait longer now, so it is easier to reach; the app
runs its state updates one after another, so a deletion waits there. Not seen, only shown with a stand-in extraction.
