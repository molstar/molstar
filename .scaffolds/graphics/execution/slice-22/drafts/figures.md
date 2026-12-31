# What a list's culls cost

Stage 0's figures, for GATE 0. The Automatic Detail preset (cartoon, ball & stick, surface), 1,200 x 800, a card of
12 GB, the camera moving a little each frame. "Cull" is the GPU time of every pass that finds or lists copies, both
phases; ms a frame.

## By layer

| Pack, distance                  | Path  | All layers | Cartoon | Ball & stick | Surface | All GPU |
| ------------------------------- | ----- | ---------- | ------- | ------------ | ------- | ------- |
| `isg_mature`, 400 Å             | off   | 0.3        | 0.1     |              |         | 14.6    |
| `MG_1184` (2.1 M copies), 60 Å  | off   | 1.0        | 0.2     | 0.3          | 0.4     | 8.1     |
|                                 | store | 0.8        | 0.3     | 0.2          | 0.3     | 8.0     |
| `MG_1184`, 2,532 Å              | off   | 0.8 to 1.0 | 0.2     | 0.2 to 0.7   | 0.4     | 4.4     |
|                                 | store | 1.2        | 0.3     | 1.2          | 0.5     | 3.7     |
| Yeast slab (6.9 M), 60 Å        | off   | 2.0        | 0.6     | 0.8          | 0.8     | 5.4     |
|                                 | store | 0.9        | 0.4     | 0.4          | 0.3     | 4.3     |
| Yeast slab, 30,000 Å            | off   | 3.0        | 0.5     | 1.1          | 1.4     | 9.2     |
|                                 | store | 2.5        | 0.6     | 0.9          | 1.2     | 7.4     |
| Yeast cell (31.5 M), 60 Å       | off   | 8.7        | 2.7     | 2.3          | 3.6     | 12.4    |
|                                 | store | 3.1        | 1.0     | 0.9          | 1.3     | 6.2     |
| Yeast cell, 800 Å               | off   | 8.8        | 3.1     | 2.8          | 4.0     | 12.9    |
|                                 | store | 3.2        | 1.0     | 0.9          | 1.3     | 7.2     |
| Yeast cell, 33,000 Å            | off   | 9.7        | 2.7     | 3.2          | 4.6     | 14.8    |
|                                 | store | 7.1        | 2.4     | 2.3          | 3.6     | 10.9    |

- **Only the cell pays for it**: up to 1.2 ms on `MG_1184`, 3 on the slab, of the cell's GPU time off the store two
  thirds. The four ms of the fourth cull (the plan's) were the cell's, on the store, before the preset's ranges.
- **Seen whole, cartoon and ball & stick draw no copy** and cost 5.2 ms off the store, 3.4 on it (all layers less the
  surface alone).
- **A layer alone in a nearly empty frame reads too long** (ball & stick 0.15 to 0.72 on `MG_1184` in two orders): the
  differences from all layers are the ones to use.

## Why a layer that draws nothing costs that

- **On the store** a group is 256 copies in a row of a page (8,192 copies of a tile, by molecule within it), its box of
  centers made on the GPU as the page is written. It is tested whole against the frustum and the pyramid, not against
  the layer's distances: those are tested copy by copy after it.
- **Off the store** there are cells, a grid by position of 32 copies on average, tested whole against all of these. But
  the copies are not in the cells' order: each copy looks up whether its cell is drawn, in both phases (31.5 M reads a
  phase and layer). No group of copies in a row is left out at once.

## Trial: the layer's distances tested by group (store)

One condition more in `groupState`, thrown away. The cell, two runs each in swapped order, the same copies drawn:

| Distance | Cull before | after | All GPU before | after | Frame before | after |
| -------- | ----------- | ----- | -------------- | ----- | ------------ | ----- |
| 60 Å     | 3.13        | 2.50  | 6.2            | 5.6   |              |       |
| 33,000 Å | 7.05        | 4.59  | 10.9           | 8.6   | 12.0         | 9.7   |

At 60 Å the frame's own time varied from 6.5 to 14 ms in a page just loaded; settled, before the change, it is 6.8 (five
runs in one page). After the change it was not timed settled.

## What the ways would save on the cell

- **Skip on the CPU** (way 1): the 5.2 and 3.4 ms, but only where nothing at all is in a layer's range: not inside the
  cell, nor for a camera within the list's sphere. The group test gives 2.5 of the 3.4 on the store without that
  condition, and something close up too.
- **See once** (way 2), on the store after the group test: all three layers 2.5 and 4.6 ms, the surface alone 1.3 and
  about 3.4 to 3.6, so at most 1.2 ms, less its own list. Under the 2 ms the plan stops at.
- **Groups off the store** (not tried): a group would be the 64 copies in a row a workgroup of the kernel takes. The
  list is ordered by molecule, not by place, so their box is wide (4,600 Å in the median). Of the 491,600 groups 2 %
  reach 0 to 300 Å seen whole; at 60 Å 25 % reach it and are in the frustum. Estimate: 9.7 to about 5 ms seen whole, 8.7
  to about 4 close up. A sphere a group is 7.9 MB, held once for the layers.
- **The lists' memory**: none of these lowers it; way 2 adds a list.

## The store's CPU time

A frame of the cell with the camera moving took 5 to 6.5 ms of CPU on the store, 3 off it, 4.0 to 4.6 of it one step,
`predictRecords`: each molecule's sphere against each level of each layer. Counted: 13 objects, 17,000 members and
81,000 stages a frame. Nearly none of the 80,000 wants reach the map of wants (their stages are made already), so the
map was not the cost, as first noted here, but five calls a stage to read its row. Read in place in one loop
(`predictStoreRecords`), the step takes about 1 ms.

CPU ms a frame on the store, before and after (two runs each, order swapped):

| Pack       | Close up   | 800 Å      | Whole      |
| ---------- | ---------- | ---------- | ---------- |
| Yeast cell | 5.9 to 2.9 | 5.5 to 2.9 | 5.4 to 3.0 |
| Yeast slab | 5.5 to 3.2 |            | 4.7 to 2.6 |
| `MG_1184`  | 2.8 to 1.9 |            | 2.2 to 1.7 |

The frame itself is no shorter, submitted as fast as it goes: the cell seen whole 9.1 ms before and after, close up 6.9
and 6.5 (four runs each, 6.1 to 7.3: not told apart). It waits for the GPU (5.4 and 8.5 ms) and the browser's own
process (3.0 by a trace, close up), not for the page. What is won is the page's: 2.5 ms a frame free for the rest.
First timed with two runs, the whole view looked 0.6 ms slower; four more did not show it.

## Read and written

Off the store a cull reads the copies' cells (4 B a copy), the cells' levels and, of copies in drawn cells, the pose; it
writes the levels' regions of slots and the draw records. On the store: the groups' boxes, positions and members of the
groups left; it writes the same and a bit a copy and group for the second phase.

## Odd figures, explained

- **The surface alone took longer than all layers** (11.2 against 5.3 ms, `MG_1184` whole): only in the first frames
  after it was hidden, its levels made again; the second time 4.5.

## Built: groups on both paths

The author's choice: groups on both paths, off the store each layer its own spheres (made with its cells, 8 MB a layer
of the cell); a layer could still read another's where they are the same. Not: one cull for the layers.

GPU time of the culls and the frame's, ms, before and after, the same copies drawn; two runs each in swapped order for
the cell, one for the others:

| Pack, distance         | Off: cull   | Off: frame   | Store: cull | Store: frame |
| ---------------------- | ----------- | ------------ | ----------- | ------------ |
| Yeast cell, 60 Å       | 8.67, 3.86  | 13.5, 8.5    | 3.13, 2.49  | see below    |
| Yeast cell, 800 Å      | 8.81, 4.01  | 14.0, 9.0    | 3.22, 2.55  | 10.2, 9.8    |
| Yeast cell, 33,000 Å   | 9.68, 4.12  | 16.0, 10.1   | 7.06, 4.58  | 11.8, 9.5    |
| Yeast slab, 60 Å       | 1.99, 0.99  | 6.0, 5.1     | 0.91, 0.90  | 10.4, 10.1   |
| Yeast slab, 30,000 Å   | 2.57, 1.92  | 9.3, 8.7     | 2.48, 1.72  | 9.4, 8.9     |
| `MG_1184`, 60 Å        | 0.96, 0.98  | 9.0, 9.0     | 0.81        | 8.8          |
| `MG_1184`, 2,532 Å     | 1.02, 1.03  | 5.1, 5.2     | 1.15, 0.93  | 4.3, 3.9     |

- **Close up on the store the frame** was 7.4 to 11.0 ms in the runs before, 9.4 and 9.6 after: not told apart, the
  GPU's from 6.2 to 5.6. Taken for the CPU's then (5.5 ms); it was not, by the CPU time halved since (above).
- **From how many copies** (`groupedInstances`, by object): tried from 65,536 on, `MG_1184` lost 0.26 ms (three objects
  of 2.1 M), `isg_mature` and `postsynstubby_2` 0.1; the slab's cartoons of 3.9 M and 2.9 M gained 0.15 to 0.35
  together. Set between: 3.1 M.
- **Memory, off the store**: the cell 2,783 to 2,816 MB at rest, its peak 3,109 to 3,144: 22 of spheres, 11 of lists.
  The plan asked for none more; the store takes none.
- **The second phase**: what the first noted of a copy's drawing is of an earlier frame where its group was skipped, so
  the list says of each group whether the first looked at it. The test without that lost a quarter of the copies.
- **First frames after a jump** (the slab, a page just loaded, four runs a build): on the store the same picture; off it
  the same copies at every level, their order in the lists another, which varies between runs of one build too.
- **Review** (one, independent): no copy missing or drawn twice by reading; fixed: the tests ran no list of poses,
  ghost, raster, moved object or changed count by groups (now existing ones run twice, `cullByGroups`), a false line in
  the spec, counts of buffers in comments. Left: every object culled on the GPU awaits two pipelines more, compiled
  beside the others.
- **Found by the CPU step's review**, older than the slice: on the store the kernel's raster size test left out the
  object's scale, the prediction had it, so a list placed at a scale below 1 lost its spheres (all of them in the test,
  at 0.5). Seen only past the raster's near plane: from close by the prediction keeps the impostors.

## The last gate

- **Quick lane**: 25,490 pass, the 13 known failures on Windows. **WebGPU**: 1,126 pass, 12 skipped. **Medium**: 1,937
  pass, one fails (below). **Pictures**: all pass, seven profiles (490 cases on WebGPU).
- Types, lint, format, the workspace's and the scaffold's checks: clean but for what is known (`closed-work` on slice-7,
  sizes of modules: none that this slice made longer by more than 17 lines).
- **The one medium failure**, `examples/struct-panel`'s start test: it waits a second for the panel's sections, too
  short beside the other files. Alone it passes three times of three; it failed so in two wide runs of an earlier slice.

## The review of the last fixes

- **One, independent**, of the sphere fix and of what keeps a member's last stage: no fault in either. By 200,000 random
  members a case against a model of the kernel in 32-bit floats: drawn by neither 3,170 to 53,962 before, none after.
- Fixed: the test of the last stage ran no levels alone, which the code before it held too; now none, one and two (the
  last two fail on the code before).
- Older, four, none reached in the viewer as it is: in the package's TODO (rows of a replaced object, the hooks' let-go,
  `freezeLevels`, the near test at large coordinates).

## At the close

- The extended test passes on the GPU (21 of its file). The author's look: "Looks good".
- **On and off the store**, ms a frame, two runs each: `MG_1184` close 7.4 and 8.3, whole 2.7 and 3.4 (the 1.4 ms it was
  slower on the store before are gone); `isg_mature` close 23.7 and 26.7, whole 2.0 and 2.0.
- **`isg_mature` close up**, slower off the store, was so before the slice (26.6 and 26.7, two runs each in swapped
  order): older, not explained, in the package's TODO.

## Proposed for GATE 0

1. The layer's distances tested by group on the store (one condition, tried).
2. Groups off the store, as the store has them: the largest saving, new code; measured after a rough version.
3. The store's `predictRecords` made cheaper.
4. Not: see once, one cull of all, the skip on the CPU.
