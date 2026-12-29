# A store page as blocks its layers share

The author's word after `memory-account.md`: a layer's tables smaller and held once, both, and the code simpler.

## Before

A page was in four places: its values in a shared block of a full page's size (`paged-poses.ts`), its record, its runs
(16 B each) and, of many runs, a member and a scale a particle (8 B) in pools of each layer's store, written again into
each layer's tables. Two allocators and a change list a store, three forms a page (runs, a particle's, runs with a
particle's scales), a second growth path of the tables for the extras.

## The design

- **A page's members packed once** (`gl/compute/page-members.ts`, `PageMembers`): its runs a word each (first 16 bits
  above, member below, a run's end the next one's first, a run of none in a gap), or a member a particle, two a word;
  then a float a run or a particle where a scale is not 1. Scales by particle make it the second form: no third. With
  them what the CPU asked the runs for: the page's members once each, its largest scale.
- **A block's members one object for the layers** (`StoreNumbers`, `BlockMembers`): found by its list where two layers
  leave out the same targets and scale the same, held while a store has the block. Its members' numbers are held with
  it, so none is another target's meanwhile. It holds what it leaves out and scales, not a layer's placement.
- **Two blocks a page in the values' buffer, each of its own size**: positions and rotations; members. Held by content
  as before (`PagedPoses.hold`), the second by its `PageMembers`. A layer that leaves out a target has other members,
  not other values. The cull and the compose bind that buffer already: no binding more (the cull has its eight).
- **A culler's table a row a page** (pose slot, the two blocks) in place of two sections, the runs' and the extras'.

Gone: the runs' and the extras' pools, their allocators, their change ranges, the tables' two sections and
`growExtras`, the culler's scan of the scales, its lists of a page's members, blocks of a full page's size. The lines
are as many as before (28 more, headers and comments of three new files among them): simpler by what is gone, two
allocators a store, a form of a page, the change ranges, not by length. The page store's file 1,098 to 600, a third of
it moved (`page-values.ts`, `block-members.ts`).

A store has one member less at most (65,535): 0xffff is none.

A fault found on the way: two layers of a list that scale by radii and do not share a pose, whose scale is the last
composed one's. The values' content compares the scaling too now.

## Measured

On the store, whole, MB, before / after; expected for the cell: about 3,390.

| | GPU | its peak while loading | The page's arrays |
| --- | --- | --- | --- |
| Full cell, three layers | 3,828 / 3,386 | 4,353 / 3,911 | 2,400 / 2,070 |
| Full cell, spacefill alone | 2,685 / 2,417 | 4,365 / 4,221 | 1,836 / 1,766 |
| The slab | 1,910 / 1,797 | 2,229 / 2,092 | 1,057 / 964 |
| `MG_1184` | 588 / 561 | 705 / 679 | 240 / 235 |
| `isg_mature` | 242 / 236 | 276 / 270 | 103 / 102 |

Of the cell's 442: the tables 240 to 9, the values with the members 705 to 496. Runs differ by up to 27 (3,413 once).

- Frames, close / whole (ms): the cell 8.9 / 16.5 before, 8.8 / 16.0 after, `MG_1184` 7.7 / 3.0 and 7.6 / 3.0, the slab
  close 4.9 to 5.4 and 4.8, whole 10.6 and 10.5.
- The cell's load: 11.5 to 12.5 s before, 11.2 to 11.8 after; the longest the page is blocked 1.4 to 1.8 s, 1.1 so.
- Pictures on freshly loaded pages, the first frame after a jump and later ones: the same pixels, or as different as two
  loads of the build before are (surfaces' colors; `isg_mature`'s second picture in 2 of 14 loads, in 2 of 6 now).

**For the fold-back**: the second page a browser opens draws 5 to 15 % slower where the CPU sets the frame's time, the
same build twice too: a pair always in one order looked like a loss of 6 %. The builds in turn, first and second. And
the card watched before and after each pair (another program's 60 % doubled the times of whichever ran beside it).

## Review

One, by another reader, on the built code. Four faults of this change, all fixed:

- At the device's limit a wanted page of a nested list could stay out: room enough in bytes, in ranges too small since
  the pages' sizes differ. More pages not wanted are let go till one is large enough (a test, failing without).
- What compared two layers' members kept every layer that had been there, colors a copy with it. The block says itself
  what it leaves out and scales.
- The room to come was counted twice at the first growth, about 34 MB (a test, failing without).
- A list refused as it is added left members whose numbers another target could get. Held once the block is there.

Older, to the package's TODO: what a page is of keeps the last asking layer's placement; the refused list's pages.
