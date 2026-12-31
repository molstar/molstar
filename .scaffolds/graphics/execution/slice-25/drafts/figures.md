# What opening a pack costs

Stage 0's figures, for GATE 0. The viewer in installed Chrome, 1,200 x 800, a page just loaded, a pack from the local
disk by Automatic Detail (cartoon, surface, ball & stick), a card of 12 GB. Seconds; one run each unless said.

## Opening

| Pack                         | Backend | First picture | Everything made | Longest layer    |
| ---------------------------- | ------- | ------------- | --------------- | ---------------- |
| `hiv1`                       | WebGPU  | 0.85          | 1.1             |                  |
|                              | WebGL2  | 4.8           | 4.8             | cartoon 3.7      |
| `isg_mature` (100 targets)   | WebGPU  | 0.87          | 1.4             |                  |
|                              | WebGL2  | 14.8          | 14.8            | cartoon 12.2     |
| `MG_1184` (568 targets)      | WebGPU  | 1.4           | 1.7             |                  |
|                              | WebGL2  | 36.4          | 36.4            | cartoon 30       |
| Yeast slab                   | WebGPU  | 5.1 to 5.6    | 5.5 to 6.3 (4)  | surface 2.2      |
| Yeast cell                   | WebGPU  | 7.8           | 8.4             | surface 2.8      |

## Without WebGPU: the cartoon

- **Of `isg_mature`'s 12 s the mesher takes 8.5** (`createTubeMesh`), the scene's commit 1.2, garbage collection 0.9,
  packing normals 0.5.
- **Every target's mesh is made at load at every grid.** Computed in Node, `isg_mature` / `MG_1184`:

| Grid (along, around) | Time (s)   | Vertices (M) |
| -------------------- | ---------- | ------------ |
| 4, 8 (the finest)    | 5.4 / 11.0 | 13.2 / 35.6  |
| 2, 4                 | 1.7 / 4.2  | 7.8 / 21.5   |
| 1, 2                 | 0.65 / 1.7 | 2.2 / 6.0    |
| the control points   | 0.08 / 0.17 | 0.13 / 0.35 |

- **A whole view draws none of it**: the layer ends at 300 Å, and each target has an octahedron far out.
- **The mesher writes vertices no triangle uses**: 102 a point at the finest grid where about 40 are used, 60 at the
  next where about 12 are.

## Trials (thrown away)

- **1. The cartoon's octahedron alone at load**, its mesh once a view is near, as a surface made on the CPU has it:
  WebGL2 `isg_mature` 14.8 to 1.3 s, `MG_1184` 36.4 to a first picture at 1.9 and all at 3.2. Close up the same picture.
- **2. With it each layer shown as it is made, the surface first**: `MG_1184` first picture 1.3 s, all 3.9. WebGPU, the
  slab, four runs each in swapped order: first picture 5.1 to 5.6 s down to 3.5 to 3.6, everything made 5.5 to 6.3
  against 5.5 to 6.1 (not told apart); the page blocked 1.46 to 1.68 s against 1.62 to 1.80. The cell, one run: first
  picture 7.8 to 6.5, all 8.4 to 9.6.

## The catch: a jump close up without WebGPU

`MG_1184`, WebGL2, the camera put 250 Å from its middle on a page just loaded:

| Build     | First frame | Everything made | Page blocked | JS heap |
| --------- | ----------- | --------------- | ------------ | ------- |
| `master`  | 22.1 s      | 31.7 s          | 24.8 s       | 8.6 GB  |
| Trial 1   | 36.5 s      | 52.1 s          | 40.5 s       | 3.6 GB  |

- **`master` freezes for 22 s in one block already**: the near targets' surfaces are made one after another without
  once letting the page go on, in the order of the list, not by distance. The commit each 250 ms shows nothing.
- Its time, by profile: the test that a surface is closed 8.2 s (`isMeshClosed`, a `Map` of edges), the density 7.9,
  marching cubes 7.1, the surfaces' volumes 1.3, packing normals 0.7.
- **The trial adds the cartoons to that block**: every near target's mesh, at all grids from the finest on.
- The closed test by typed arrays, the same answers on closed and open meshes: 1.9 times as fast at 1,800 triangles, 3.7
  at 20,000, 11 at 180,000, 24 at 1.3 million.

## With WebGPU: the slab

About 4.5 s busy, in slices under 50 ms, little idle:

- cartoon 1.4 s: the tubes' bounding spheres 0.37, render objects 0.33, colors by hierarchy 0.12;
- surface 2.0 s: atoms' radii fitted to each grid 0.47, levels of color 0.38, spheres of instances 0.24, merging 0.13;
- ball & stick 0.46 s;
- the first commit 0.6 s, its merged objects 0.5: the culls' rows 0.28, uploads 0.24.

No one part stands out. The page is blocked 0.4 to 0.5 s at once by that commit, and 0.4 as the file is read.

## The same block as a pack opens

`MG_1184` on WebGL2 with trial 1: after its first draw the page is blocked for 1.6 s. By profile it is `makeFar` again,
the surfaces of the targets large enough to be wanted in the whole view, made in one go (density 0.56 s, the closed test
0.16, volumes 0.1). Not shader programs, as first guessed.

## Built: A to C, WebGL2

One run each; to be timed again at the end, runs in swapped order.

| Pack         | First picture, `master` | Now    | Everything, `master` | Now    |
| ------------ | ----------------------- | ------ | -------------------- | ------ |
| `hiv1`       | 4.8 s                   | 0.68 s | 4.8 s                | 0.88 s |
| `isg_mature` | 14.8 s                  | 1.24 s | 14.8 s               | 1.7 s  |
| `MG_1184`    | 36.4 s                  | 2.97 s | 36.4 s               | 5.0 s  |

`MG_1184`, the jump to 250 Å: everything made after 24.3 s (31.7), the page blocked 18.8 s in all (24.8), the longest
block 725 ms, one molecule's surface. Frames that only merge groups again: 4.7 s in sum, one of 656 ms (82 surfaces in
33 groups at once), the others under 0.4.

- **What makes a group cheap to merge again is its bytes, its copies' too**: by triangles alone two groups held 0.4
  million copies of three targets.
- **The mesher**, real packs, finest grid to coarsest: 2.8 s to 1.05, 1.17 to 0.48, 0.45 to 0.2 (`isg_mature`); 1.4 to
  0.6 at the coarsest (`MG_1184`). The same triangles by corner, 5 to 23 % fewer vertices.
- **A list's cartoons all made for an export** (Node): `MG_1184` 17.4 s, 19.6 at once as before.

## Pictures at rest

The same as `master`'s but the insides of surfaces, which `master` draws unlit in most views. Its cause is older and on
both backends: whether an object draws both sides (`uDoubleSided`) was a value of the material, which all objects of a
representation share, and a one-sided and a two-sided object have been two of one material since sides follow a target's
quality. The object made last told both. Now a value of the object, with a test on both backends.

## Built: D, the surface first, WebGPU

Four runs a build in swapped order, the same code with `first` and without; first picture / everything on the GPU:

| Pack       | At once                 | Surface first           | Means                                     |
| ---------- | ----------------------- | ----------------------- | ----------------------------------------- |
| Slab       | 5.3 to 5.6 / 5.7 to 6.4 | 3.9 to 4.0 / 6.3 to 6.4 | 1.5 s sooner, all made 0.23 s later       |
| Whole cell | 7.2 to 7.9 / 7.7 to 8.4 | 5.7 to 6.1 / 8.4 to 8.8 | 1.86 s sooner, all made 0.36 s later      |

Within the limit set for keeping it (0.5 s). The price is a second commit and frames between: the page is blocked 0.6 s
more in sum on the cell, no block longer than before (0.64 s against 0.79).

## Everything together, WebGL2

Two runs each, after the review's changes; first picture / everything:

| Pack         | `master`    | Now         |
| ------------ | ----------- | ----------- |
| `hiv1`       | 4.8 / 4.8   | 0.67 / 0.85 |
| `isg_mature` | 14.8 / 14.8 | 0.49 / 1.5  |
| `MG_1184`    | 36.4 / 36.4 | 1.2 / 6.1   |

Before D `MG_1184` was 3.0 / 5.0: the second more is frames drawn of the surface while the cartoons are made, culled on
the CPU (1.8 s of 6 by profile, 35 ms a frame). Its goal of all in 5 s is missed by it, the first picture's met by far.
The jump to 250 Å as before the review's changes: made after 24.4 and 24.6 s, the longest block 0.66 and 0.64 s.

Exports after the review's changes (Node, the exporter's selection): every cartoon of the three packs written once, the
same corners and copies as made whole at load: `hiv1` 40 of 40, `isg_mature` 100 of 100, `MG_1184` 568 of 568.

## Final, after both reviews

Each in a turn of the machine alone, two runs a build in swapped order (four for the last row); first picture /
everything made, in s:

| Pack, backend                       | `master`                  | Now                       |
| ----------------------------------- | ------------------------- | ------------------------- |
| `hiv1`, WebGL2                      | 4.8 / 4.8                 | 0.66 to 0.73 / 0.86 to 0.91 |
| `isg_mature`, WebGL2                | 14.8 / 14.8               | 0.49 / 1.5                |
| `MG_1184`, WebGL2                   | 36.4 / 36.4               | 1.2 / 5.6 to 5.8          |
| `hiv1`, WebGPU                      | 0.83 / 1.07               | 0.76 / 1.22               |
| `isg_mature`, WebGPU                | 0.79 / 1.24               | 0.79 / 1.25               |
| `MG_1184`, WebGPU                   | 1.30 / 1.70               | 1.49 / 2.10               |
| Slab, WebGPU                        | 5.2 to 5.3 / 5.9 to 6.0   | 3.5 to 3.7 / 5.5 to 5.7   |
| Whole cell, WebGPU                  | 6.9 to 7.1 / 7.4 to 7.7   | 5.0 to 5.1 / 7.3 to 7.4   |
| `MG_1184`, WebGPU, D alone out / in | 1.28 / 1.63               | 1.52 / 2.08               |

- **D costs a pack that opens fast with WebGPU**: `MG_1184` is seen 0.2 s later and complete 0.45 s later. Its layers'
  pipelines and frames come one after another, and the second commit runs before the first picture is drawn.
- **The jump to 250 Å in `MG_1184`**, WebGL2: all made after 24.7 s (29.3 on `master`), a frame then 41.7 ms (45).
- **The jump in `isg_mature`**: all made after 10.4 and 14.1 s (13.4, 13.5), a frame 35.6 ms on both. Its four longest
  blocks are 1.3 to 1.8 s, one molecule's surface each (6.9 s in one block on `master`): marching cubes, by profile.
- **Pictures at rest** against `master` with only the sides' fix: WebGPU the same to the pixel; WebGL2 none to 18 of
  960,000 pixels over 8 levels of 255 apart, by the run.
- Figures of an evening's earlier runs were taken beside another session's test lanes and are not used.

## On `master` with slice-23 and slice-24 merged

Two runs a build in swapped order, each in a turn of the machine; first picture / everything made, in s:

| Pack, backend        | `master` (`60d8f77e7`)    | Now                     |
| -------------------- | ------------------------- | ----------------------- |
| `hiv1`, WebGL2       | 4.6 to 4.8 / 4.6 to 4.7   | 0.63 to 0.88 / 0.87     |
| `isg_mature`, WebGL2 | 11.1 to 11.2 / 11.1       | 0.48 to 0.72 / 1.5      |
| `MG_1184`, WebGL2    | 34.0 to 35.4 / 33.8 to 35.2 | 1.2 / 6.0 to 6.1      |
| `hiv1`, WebGPU       | 0.83 / 1.05 to 1.27       | 0.81 / 1.46 to 1.52     |
| `isg_mature`, WebGPU | 0.83 / 1.51 to 1.58       | 0.83 / 1.54 to 1.55     |
| `MG_1184`, WebGPU    | 1.42 / 1.81 to 2.03       | 1.57 / 2.00 to 2.06     |
| Slab, WebGPU         | 5.2 to 5.7 / 5.9 to 6.7   | 3.8 / 6.2               |
| Whole cell, WebGPU   | 7.8 to 7.9 / 8.2 to 8.4   | 5.5 / 8.3               |

`master` is faster without WebGPU than it was (`isg_mature` 14.8 before): slice-23's mesh has fewer corners of its own.

The mesher alone against slice-23's, both packs' traces: 9 times as fast at the finest grid, 5 to 6 at the next, 5, 2.7
to 2.8 and 2.1 at the coarsest, where a quarter of the vertices were of no triangle.

Exports: every cartoon the same corners and copies as made whole at load: `hiv1` 40 of 40, `isg_mature` 100 of 100,
`MG_1184` 568 of 568.

### With slice-26 merged too

WebGPU, two runs a build in swapped order, a new Chrome profile (no shaders cached); before it / with it, in s: the first
picture as before (`isg_mature` 0.77 to 0.81 / 0.84, `MG_1184` 1.53 to 1.58 / 1.60), everything made later (1.29 to 1.55 /
1.94 to 2.05, 2.05 to 2.18 / 2.55). WebGL2 as before.

Why: the sphere raster's two pipelines take 0.7 to 0.9 s to compile before it and 1.3 to 1.5 with it, and all made waits
for them. Its shader now holds the farthest backs' branch too (`uDepthBack`, with clipping of its own), which
illumination alone draws. A pipeline of its own for the backs, compiled with illumination, would take it out: not done.

## The last gate

On `4ad43eeb1` (merged with slice-26), then with the test fixes below.

- **Quick lane**: 25,837 pass, the 14 known failures on Windows. Eight more, all of `search-box` (the command menu's),
  only as three runs shared the machine: they pass in the same group run alone. Which wait is too short: not looked at.
- **WebGPU**: 1,267 pass, 12 skipped. **Medium**, with native GL: 2,082 pass. **Heavy**, the graphics': 12 pass.
- **Pictures**: all pass, seven profiles (497 cases on WebGPU).
- Types, lint, format, the workspace's and the release's checks: clean. The scaffold's: what `master` has (`ids`,
  `closed-work` on slice-7, `canvas3d.ts` past its baseline: 2,193 lines there, 2,198 here). `representation-far.ts` is
  988 lines (738 before): over the 800 at which it says why it stays whole.

Failed first, each with its cause:

- **A test of the levels a moving view tells** (`webgpu-gpu-culling`): a view is told at most once in 100 ms, and the
  test counted on its fourth view falling within them. 120 ms put before the count, both its cases fail; told by its own
  draw, as the views before it, it passes with and without them. Of the test alone.
- **74 pictures of `webgl1-minimal`** (WebGL1 without extensions), so on `master` too: five cases draw spheres and did
  not say that they need `EXT_frag_depth` (four of `renderer/environment`, #2140; `gaussian-splats/light`, #2151); every
  case after one of them on its page failed with it. With `requires` on the five: 234 pass, 263 skipped. CI runs the
  smoke cases alone and did not show it.
- **The cull's time by stages** (heavy): 2.52 ms for a bound of 2.45 beside the other heavy files; alone it passes four
  times of four.

**The jump to 250 Å** on the merged code, WebGL2, two runs a build in swapped order, `master` (`60d8f77e7`) / now:
`MG_1184` all made after 34.6 and 29.9 s / 24.2 and 24.2, the longest block 23.3 and 19.9 s / 0.71 and 0.71;
`isg_mature` after 14.0 and 14.0 / 10.3 and 10.2, the longest block 6.8 and 6.9 / 1.7 and 1.8. A frame then: 44 / 42 ms,
35 / 36.
