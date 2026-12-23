# Several visuals of a copy: one cull, a map a visual

A candidate of `slice-10`, picked at a gate only where the testbed calls for it (its plan). Since written: particle
targets have no ball & stick (its examples hold for structure representations); a far level is drawn inside the kind's
own objects, not a shared sphere stage (4); off the store visuals are resident, a second cull (1).

## Intent

The visuals of one copy (a cartoon and sticks; ball & stick's spheres and bonds) share its poses and one cull: the
copy's level is picked once and every visual reads it, so they change together, and far out the copy is drawn once,
not once a visual over the same atoms. Need G43 ([sources](../../../sources/README.md#levels-of-detail)); builds on
`slice-9`'s draft (levels, stages, a member's map, size corrections).

## Precedents

- Mesoscale viewers with one instance buffer per ingredient and several drawing passes over it: taken, the instances
  culled once and read by every pass; not taken, a pass a level.
- The package's own: `PagedShare` (one cull a store, the other objects write their records), `StoreObject.extras` (a
  member's record in another object): taken, widened from a store's objects to its visuals.

## Decision

### 1. A store an instance source

- **The poses and the cull a copy's, once**: every visual of the source's representations is a member of one store,
  with its own stages and map.
- **One level, a map a visual**: the cull picks a copy's level once; each visual looks up its own stage; the
  boundary's spread and the dither's pick are shared, so visuals changing at one level fade together.

### 2. Overlapping and concurrent visuals

- **Overlapping** (a cartoon and sticks): visuals over one copy, of any selections, both drawn near on purpose. A
  visual over a subset has its own reach and errors: a ligand's sticks reach their far or empty stage long before the
  chain's cartoon.
- **Concurrent** (ball & stick's spheres and bonds): overlapping visuals whose selections are the same. Nothing of
  their own: their stages change by their own errors, their size corrections are coupled (3), they reach the copy's
  stage together. A stage stays of one kind.
- **The empty stage** also where the copy's stage covers the visual (4).

### 3. Corrections coupled across visuals

- **A correction is to the copy's finest look**, over the visuals of one selection: a visual's empty stage gives its
  area to the visuals still drawn over those items, as a stride's dropped items to the kept. Ball & stick without its
  bonds: the spheres' scale times `√(1 + A_bonds / A_spheres)` by area (`∛(1 + V_bonds / V_spheres)` by volume), from
  the radii and bond lengths once a target, overlap ignored.
- **Stored with the maps**, a (visual, level) uniform, multiplied with the stride's scale.
- **It follows what draws**: a visual hidden, or drawn by another stage than its map's (the fallback), changes the
  others' correction. Visuals of other selections keep their own.

### 4. The copy's stage at far levels

- **Past a level its error sets**, the visuals' maps merge into one stage of the copy, drawn once inside an object that already draws it.
- **Marks and picks** are a visual's near and the copy's in the merged stage.

## Defaults

With no setting, a reader sees each visual as today near; far out the copy once, in the merged stage's colour
(Tensions); ball & stick past the bonds' empty stage as spheres grown to the copy's area, not separate beads. Dark
and light alike.

**Mock**: none: no new control. Images of a cartoon with ball & stick over the same chains, near, middle and whole,
at the default pixel size, stand for it at Gate 1. **Precedent**: one instance buffer read by several passes.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| the merged stage's level | by its error | one copy drawn once | a representation's setting to join earlier |
| the merged stage's colour | not built (Tensions) | — | the theme's by copy, the visual covering most area, a blend |

## Rejected alternatives

- **A stage of several kinds** (a level of balls and sticks together): a level ready only where every kind is made,
  the kinds' looks tied.
- **Larger balls standing in for the bonds**: one visual imitating another; a coupled correction instead.
- **A store a representation, as now**: the poses twice, a cull each, levels picked apart.

## Consequences

- `_spec/particle-store.md`, sections 1–2, change: a store is an instance source's, its members its representations' visuals.
- A page moved in place and the marking pass by marked copies are designed again on a store of several
  representations.
- Representatives: a cartoon with ball & stick over the same chains against two stores (frame time, the poses' bytes).

## Tensions

- **The merged stage's colour**: the theme's by copy, the visual covering most area, or a blend.
- **Visuals of different selections**: whether they share a store (a source's poses for both) or only visuals of one
  selection do; a store of a pocket's sticks and a chain's cartoon culls the chain's copies for both.
- **The look between**: ball & stick without bonds, corrected, before the merged stage; or a representation's setting
  to join the copy's stage earlier.

## Self-check

The claim: a copy's visuals are members of one store and differ only in their maps. Negated: a visual its own store.
That world explains today's two culls and two picks of a level, and the copy drawn twice far out. Built: the shared
store, maps a visual, coupled corrections, the merged stage. Carried: its colour, different selections.

## In the specs

| Decision | Where |
|---|---|
| a store an instance source; its visuals members | particle-store › 1 |
| a map a visual; one level a copy; coupled corrections; the merged stage | particle-store › 2 |
