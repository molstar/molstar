## Graphics

- [5.x] Fix the instance culling grid keeping the previous bounds after a mesh-only geometry update (`sizeFactor`, `stride`): the grid's cells and batches are built again about the new invariant sphere, the LOD values' version refreshed (#2098)
