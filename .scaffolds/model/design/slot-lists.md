# Slot lists: particles in pages of slots, a version's changes by identity

## Intent

A view over a large set of particles (tiles coming and going, a list edited as it is used) changes a little at a time.
A slot list keeps each particle at a slot for its life, in pages, and says what changed from the version before, so a
consumer (a page store, a theme) updates by the change, not by the list.

## Precedents

- Paged virtual memory and slot maps (a stable handle per item, storage by page): taken, a stable slot and pages of
  slots with gaps; not taken, compaction (a slot never moves).
- Persistent data structures' structural sharing: taken, a version knows the one before by identity, its unchanged
  pages the same objects.

## Decision

- **Slots and pages**: `ParticleList.pages` set, `count` the slots, a page a slot range with a flat list of its own, the
  slots no page holds gaps; a flat list (no pages) as it is.
- **A version's changes by identity**: a slot list made with `from` records the change from its pages (`pagesFrom`):
  pages added and removed by identity, and a page replaced at the same start by one of the same particles posed
  otherwise (`Particle.isSamePoses`) `posed`, neither added nor removed. `ParticleSlots.getChanges` returns it where the
  list is the next version, else nothing (built again).
- **A page given other targets alone is retargeted**: replaced at the same start by its particles where they were (the
  same coordinates and rotations, one line of moves) with another `targetMapping` (`Particle.withTargets`). What a
  consumer keeps by slot of the particles (poses, marks) stays valid; what it derived from the targets (a target newly
  mapped, a target's own color) is its own to check.

| Replacement at the same start | Class |
|---|---|
| the same page object | none |
| the same poses' line (`withPoses`), with or without other targets | `posed` (written again whole) |
| the same particles where they were, other targets (`withTargets`) | `retargeted` |
| anything else (moved, other particles) | `removed` and `added` |

## Rejected alternatives

- A consumer diffing two versions itself: every consumer pays it and they may disagree.

- Classes judged by each consumer: two consumers would class one change two ways.
- A retargeted page by comparing every particle's position: a pass of the page per step, where identity answers it.

## Consequences

- A consumer reads four classes; one that keys nothing by target takes `retargeted` as no change.

## Tensions

- Identity is cheap and exact; a page of the same particles rebuilt otherwise (new arrays, equal values) is seen as a
  new page.

## Self-check

The claim: a version's change by identity is what consumers need. Negated: consumers need the kind of a replacement.
Both hold: the classes are the kinds, each by identity.

## In the specs

| Decision | Where |
|---|---|
| Slots and pages; a version's changes by identity; retargeted | model › 5. Other models › Slot lists |
