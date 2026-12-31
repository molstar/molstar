## Plugin: Automatic Detail of particle lists

- A pack is seen by its surfaces before its cartoons and ball & stick are made (WebGPU: the full yeast cell after 7.8 →
  5.5 s, a slab of it 5.4 → 3.8; one that opens in under 2 s anyway takes up to 0.5 s longer). For layers set by hand:
  `first` of `setParticleLayers`' spec, the layer shown first where the list has none yet.

## Graphics: particle targets without WebGPU

- Cartoons drawn as meshes are made at their coarsest as a list is loaded, their finer levels as a view nears, within
  `lodNearMemory` (256 MB by default) as surfaces are: `MG_1184` opens in 6 s instead of 34 and is seen after 1.2,
  `isg_mature` in 1.5 s instead of 11. A geometry export makes the finest of all first.
- Surfaces a view nears are made in short turns, the nearest molecules first, the page drawing meanwhile: a jump into
  `MG_1184` stopped it for 22 s at once, now for 0.7 at most. The surface of one very large molecule is still made in
  one go (1.7 s in `isg_mature`).
- An image waits for its levels of detail as long as more of them are made, `Canvas3D.whenLevelsMade` too: `maxMs`
  counts from the last one made.
- Cartoons built as meshes (structures' too) are made in less than half the time, at the coarsest level with a quarter
  fewer vertices.
