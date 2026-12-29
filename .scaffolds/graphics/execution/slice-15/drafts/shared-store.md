# STORE: one copy of a page store's values and poses for a list's layers

Measured, the full cell on the store (three layers): 7,619 MB, of them poses 2,882 and values 2,115, a third of each
one layer's. Held once: 3,331 less. The tables (80 a layer), group boxes, regions and lists stay a layer's.

## What is a list's and what a layer's

A composed pose names two numbers of its layer's: its store index (its page's number) and its member. Everything else in
it, and the values, are the list's. So the numbers are made the list's too, and nothing of a pose is a layer's:

- **`StoreNumbers`** (CPU, `target/store-numbers.ts`): the page numbers and the targets' members for all stores of a
  list's layers. A block's pages are numbered by its place (its first slot), whatever stands there: a layer a version
  behind has the same numbers for other particles, so a frame step takes no numbers of its own. What a page is of (its
  list and the centers it is composed with, compared by value) is one object for all stores that hold it: the GPU's key.
- **`PagedPoses`** (GPU, `gl/compute/paged-poses.ts`, out of `paged-cull.ts`): values, poses and the layers' fronts,
  held by content, a count of cullers each. A culler's tables already give a page its value block and its first slot, so
  two versions of a page stand beside each other, each layer reading its own.
- A layer keeps: its store (records, runs of what it draws, extras), its tables, group boxes (of what it draws: a page's
  other targets must not grow them), members' centers and reaches, stages, regions, lists.
- Each layer composes the pages it holds: its group boxes are made there, and what one leaves out (a target of a kind it
  does not draw) another writes. Those both draw are written twice, the same words.
- The fronts are blocks before the poses, each read from its own on, as off the store (`pose-sets.ts`). Room for four of
  the first at most, and a 64th of what the device binds.
- Where the device's limit has no room for two versions of a list, the layer that finds none takes a set of its own from
  then on, every page written into it: no copy missing while the others follow.

## What is not shared

- A list with templates: its copies' poses are a frame's own slots behind the poses, its leaf pages come by one culler's
  wants. It keeps numbers and buffers of its own, by the same code.
- Lists of which half of the pages or more are not the other's: numbers of its own.

## Open, not done

- The room is not made smaller: a list posed whole anew holds two versions while its layers follow one another, and
  keeps that room.

## Measured

The full cell on the store, whole (MB): 7,619 -> 4,286, the peak 8,144 -> 4,812 (indices 1,110, poses 963, data pages
950, values 705, tables 240). Off the store as before (3,003). Frame times against the committed state (ms, close and
whole, medians of three runs): the cell 9.0 and 16.6, `MG_1184` 7.7 and 3.0, `isg_mature` 22.1 and 2.2, each as before.

## Review

Three faults, each with a test that fails without its fix, none seen in the packs:

- A second layer threw where a page holds a target its list's table has no entry for (`areSameCenters` asked for its
  center).
- At the device's limit a layer's larger front took slots of another's, which then read its store in the middle of its
  update: copies missing for some frames. The layer that asks leaves the set instead (`setFront`, `leaveSet`).
- A member's center kept for a target's return could be the one of before the target was replaced: asked each time now.
