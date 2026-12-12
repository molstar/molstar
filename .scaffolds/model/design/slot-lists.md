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

## Rejected alternatives

- A consumer diffing two versions itself: every consumer pays it and they may disagree.

## Consequences

- A page rebuilt with other targets alone (`ParticleList.withTargets`) is removed and added: a consumer writes it again
  and drops what it held by its slots.

## Tensions

- Identity is cheap and exact; a change that keeps the particles but makes a new page object is seen as a new page.

## Self-check

The claim: a version's change by identity is what consumers need. Negated: consumers need the kind of a replacement.
That world explains a page given other targets read as removed and added; `posed` answers it for poses alone.

## In the specs

| Decision | Where |
|---|---|
| Slots and pages; a version's changes by identity | model › 5. Other models › Slot lists |
