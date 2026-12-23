# Plan: several visuals of a copy over one cull

## Status

- **Current**: proposed, nothing built. Decisions open (see Open).
- Builds on [lod-ladder.md](lod-ladder.md) (levels, stages, a member's map, size corrections, far spheres) and moves
  the page store's unit (`packages/graphics/_spec/particle-store.md` §1–2: a store a representation's slot list).

## Question

- **A store is a representation's.** Visuals of one copy in two representations (a cartoon and sticks) are two stores:
  the poses twice, a cull each, levels picked apart.
- **A representation's visuals** (ball & stick's spheres and bond cylinders) change level each by its own chain.
- **Far out every visual draws the copy again** over the same atoms: the copy drawn twice, a transparent one's
  transparency twice.

## Design

### 1. A store an instance source

- **The poses and the cull a copy's, once**; every visual of the source's representations a member with its own
  stages and map (lod-ladder.md 1).
- **One level, a map a visual**: the cull picks a copy's level once; each visual looks up its stage; the boundary's
  spread and the dither's pick shared, so visuals changing at one level fade together.

### 2. Overlapping and concurrent visuals

- **Overlapping** (a cartoon and sticks): visuals over the same copy, of any selections, both drawn near on purpose. A
  visual over a subset has its own reach and errors: a ligand's sticks reach their far or empty stage long before the
  chain's cartoon.
- **Concurrent** (ball & stick's spheres and bonds): overlapping visuals whose selections are the same. Nothing of
  their own: their stages change by their own errors, their size corrections are coupled (3), they reach the copy's
  stage together. A stage stays of one kind (not a set of parts: a level of two kinds made a level ready only where
  every kind was, and tied the kinds' looks).
- **The empty stage** also where the copy's stage covers the visual (4).

### 3. Corrections coupled across visuals

- **A correction is to the copy's finest look**, over the visuals of one selection: a visual's empty stage gives its
  area to the visuals still drawn over those items, as a stride's dropped items to the kept. Ball & stick without its
  bonds: the spheres' scale times `√(1 + A_bonds / A_spheres)` by area (`∛(1 + V_bonds / V_spheres)` by volume), by
  the radii and bond lengths once a target, overlap ignored; measured where it matters.
- **Stored with the maps**, a (visual, level) uniform, multiplied with the stride's scale.
- **It follows what draws**: a visual hidden, or drawn by another stage than its map's (the fallback), changes the
  others' correction. Visuals of other selections (a chain's cartoon, a pocket's sticks) keep their own.

### 4. The copy's stage at far levels

- **Past a level its error sets**, the visuals' maps merge into one stage of the copy (its sphere stages,
  lod-ladder.md 4), drawn once, not a visual's each over the same atoms.
- **Marks and picks** a visual's near, the copy's in the merged stage.

## Steps

1. **A store an instance source**: a source's representations' visuals members of one store; one cull. Measured on a
   cartoon with ball & stick over the same chains against two stores: frame time, the poses' bytes.
2. **Maps a visual and the empty stage**.
3. **Coupled corrections** of one selection.
4. **The copy's merged stage** far out; its marks and picks.

## Open

- **The merged stage's color**: the theme's by the copy, the visual covering most area, or a blend.
- **Visuals of different selections**: whether they share a store (a source's poses for both) or only visuals of one
  selection do; a store of a pocket's sticks and a chain's cartoon culls the chain's copies for both.
- **The look between**: ball & stick without bonds, corrected, before the merged stage; or a representation's setting
  to join the copy's stage earlier.
- **Changes in place and marking**: a page moved in place and the marking pass by marked instances designed again on
  a store of several representations.
