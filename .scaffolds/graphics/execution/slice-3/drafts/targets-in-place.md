# Draft: a target's geometry replaced in place

For [page-store](../../../design/page-store.md); folded into it when agreed. T1 is `@molstar/model`'s, written into
`packages/model/_spec/` by the lane.

## T1: a page given other targets is retargeted

`ParticleSlots.create` with `from` (`model/particles/particle-slots.ts:170–189`) diffs the pages by identity: a replaced
page is `posed` where `Particle.isSamePoses` holds (the same line of poses), else removed and added. A page rebuilt by
`ParticleList.withTargets` (`particle-list.ts:2038–2066`: the same particles, `movedFrom` of the same line with the
identity, another `targetMapping`) is neither: today it is removed and added. It is reported as `retargeted`
(`ParticlePagesChange.retargeted`): its slots, particles and poses the old page's. Why: what a page's consumer keeps by
slot (store pages, layers, marks) stays valid; only what is keyed by a target changes.

## T2: the store replaces the changed members

The paged object's update (`target/paged.ts:657–855`) finds the known ids whose `ParticleTarget` changed (today
`isSameTargets` at `:177–184` fails and `:678`, `:697` make everything again). Where props, theme and mode are the same
and every changed target is still drawn by the store's geometry (`placementOf`'s `accepts`), it:

- forgets those ids' members (`byTarget`, `acceptedByTarget`) and makes them again (`getMember`);
- fills each pool member holding one (`fillMergeRecord`) and replaces its geometry (`Merged.replaceGeometry`), as a slot
  given another target is today (`:731–756`), its reach and the object's bounds recomputed;
- takes `retargeted` pages as no page change (nothing written), `posed`, `added` and `removed` as today.

A changed target the store would no longer draw resets as today.

## Tests

- Model: a page by `withTargets` is `retargeted`; by `withPoses` `posed`; another list `added` and `removed`.
- Graphics: a store of 3 targets, one given another `ParticleTarget`: 0 pages written, 0 resets, 1 `replaceGeometry`,
  the object the same; the member's values those of the new target; a target turned to another geometry kind resets.
