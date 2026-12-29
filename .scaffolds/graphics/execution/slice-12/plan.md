# Plan: slice-12 (draft, for the author)

The loop is `loop.md`, filled from the method's [template](../../../_method/loop.md) as this plan's first item; the
items are [checklist.md](checklist.md).

Work id `slice-12`, after `slice-11`. **Ball & stick targets**: a particle target drawn as balls and sticks, on and off
the page store, with levels by distance as every other kind.

## What earlier works taught this plan

- **Neither the packs nor the target code have bonds**: a pack stores a target's sites, radii, elements and traces.
  Targets of a structure have their structure's bonds.
- **A target has one kind of geometry today.** Balls and sticks are two over the same poses. The draft
  [copy-visuals.md](../slice-10/drafts/copy-visuals.md) (G43) designs one cull for several visuals, and the balls grown
  where the sticks are dropped; this work takes the part for the visuals of one representation.
- **"No sharing yet"** (the author) was said of several representations of a list; it stays so for those.
- **Both paths, comparable cost, the same features** (the author); differences explained and inherent.
- **A target's values differ within an object** (`slice-11`): what is read of an object's first target is wrong for the
  others (sides, groups' offsets); such a value is in the merge key or read by target. Sticks and balls are two objects.
- **One bounding sphere a copy**, for every kind, level and path (`slice-11`): balls and sticks take their target's.
- **A color level reads a group a vertex** (`slice-11`): a stick has an atom at each end, so two groups.
- **The testbed's action stays** through this work (the author); FINALIZE here removes it or keeps it.
- **Structures have the parts**: sphere and cylinder impostors, and a ball & stick representation to compare with.

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `slice-10` | a copy's visual effects | layers by distance, on and off the store alike |
| `slice-11` | levels of color | a copy's coloring by the metric its visuals change by |
| `slice-12` | ball & stick targets | a copy's balls and sticks over one cull, colored by those levels |

## Done when

- A target drawn as ball & stick looks as the same molecule's structure representation does near (images, the author).
- The same on and off the store, at a comparable cost.
- No jump of size or color where the sticks end, and none where it hands over to a cartoon or surface (images).
- Picking, marking, clipping, layers of a loci and geometry export work as for spacefill.
- With no ball & stick drawn, nothing changes: no memory, no time.

## Gate 0

1. **Where bonds come from**: stored in the pack by the converter, or found from distances at load. **Recommended**:
   found once a target from distances and elements, as structures without bond records have them, and measured on the
   largest targets; stored in the pack where that is too slow. A target of a structure uses its structure's.
2. **One cull for balls and sticks** of one representation, sharing poses. **Recommended**: yes; sharing between
   representations stays out.
3. **Far levels**: sticks dropped by a level's error, the balls grown to the look of both. **Recommended**: as the draft
   has it, the correction by area.
4. **Targets without atoms** (coarse beads): no ball & stick, or balls alone. **Recommended**: balls alone.
5. **Bond orders and aromatic rings**: **recommended** out, single sticks only.

## Stages and lanes

- **Stage 0**: `loop.md`; a design draft (bonds, a representation of two visuals over one cull, levels, both paths) and
  its review; GATE 0.
- **Stage 1 and after**: picked at GATE 0. Expected: bonds of a target; ball & stick off the store; on the store; levels
  and their corrections; the testbed's presets with it.
- **Last stage**: GATE: last; FINALIZE.

## Testing strategy

Bonds quick, against a structure's own; the draws on Dawn, on and off the store, and on GL in the fewest cases; looks by
images against the structure representation; frame times by the kept script (`scripts/frame-times.mjs`).

## Known risks

- Bonds by distance on targets of over a million sites: time and memory at load.
- Sticks about double a copy's items near: room on the store.
- A pack written with bonds is a new block of the format (unreleased, so it can change).

## Out of scope

Sharing poses and one cull between representations; bond orders; ball & stick of a selection of a target's sites.
