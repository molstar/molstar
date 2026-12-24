# Plan: slice-10

The loop is `loop.md`, filled from the method's [template](../../../_method/loop.md) as this plan's first item; the
items are [checklist.md](checklist.md).

Work id `slice-10`. **A copy's visual effects**: several representations of a particle list combined into one look by
distance and by layering, as the Automatic Detail preset does for a structure, at mesoscale, on and off the page store.
The aim is to be able to make a variety of effects, not a strict mapping inside the graphics layer: what has to change
inside is what the effects show they need. An app has to control exactly which visuals are visible together and how
their display overlaps, so the effects are made through a small API that the testbed is the first app of. It starts with an interactive testbed in the viewer; each gate picks the
next items from what the testbed shows, so the stages after the first are candidates, refined as the work goes
(the author: "We will need to refine the slices exact content as we go along"). Need G43
([sources](../../sources/README.md#levels-of-detail)); the earlier direction is
[drafts/copy-visuals.md](drafts/copy-visuals.md), now one candidate among the others.

## What `slice-9` taught this plan

- **A far level is drawn inside the kind's own shader and render objects**, not handed off to another kind's
  (`levels-of-detail.md` §6; an octahedron of the target today): a copy drawn once far out is asked the same way, a
  level inside an object that already draws the copy.
- **GPU geometry off the store is resident**, its level picked on the GPU, every copy drawn: off and on the store are
  two culls, and the testbed runs both.
- **Sharing was set aside** ("No sharing yet"): several representations of a list each keep their own data and cull
  until the testbed measures what that costs.
- **A switch never leaves a copy out, not even for a frame** (the author): a band's ends and a representation's swap
  keep the last drawn until the next is, as switches do (`particle-store.md`).
- **Particle targets have no ball & stick**: spacefill, the three surfaces and the cartoon. The effects are made of
  those.
- **Checks run what a change reaches**; the full set once at the end (the author), Dawn files kept short of CI's limit.

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `slice-9` | one ladder | a level a distance for any data; stages a target in one cull |
| `slice-10` | a copy's visual effects | several representations of a list made into one look by distance and layering |

## The control API (COMPOSE)

What an app says and gets back, validated before the effects are built on it:

- **Say**: a list's visuals as layers, each a representation and how it shows: in a distance band (min, max, overlap)
  or at every distance; layers that hand over at a boundary written once (the boundaries and one overlap), not as
  each representation's `lod` kept complementary by hand. Today the hand-over is exact only where one band's max less
  its overlap equals the next band's min with the same overlap (`fadeLod`): the API makes that the only way to write
  it.
- **Get back**: which layers draw at a distance and their shares (a CPU mirror of the shaders' band), so an app and a
  test can check what will be seen without a frame.
- **Checked against the frame**: each layer drawn in its own flat colour across a hand-over, every pixel covered by
  exactly one layer (no holes, no doubles) where the API says so; on and off the store, for every kind a layer can be.
- **Where it lives**: a pure part in the graphics layer (bands to each representation's `lod`, the mirror) and a
  helper in the plugin that applies layers to a list; Gate 0 asks.

What exists: each representation's `lod` param and its shader fade (dithered, complementary by the rule above);
Automatic Detail writes its three ranges by hand. No mirror, no check that two representations' bands meet.

## The testbed (TESTBED)

A temporary action in the viewer app (`apps/viewer` only, nothing in the plugin's registry; removed or kept by the
author's word at FINALIZE), on a particle list: **Visual effect (test)**. It adds representations to the list by a list
of layers through COMPOSE (the testbed is that API's first app), each a target type (spacefill, cartoon, Gaussian, blob or molecular surface), its distance band (the `lod`
param: min, max, overlap), its opacity and its colour theme; and the page store (`pageStore` auto or on) for all of
them. Running it again replaces the layers it made, so on and off the store is one click; each layer stays tunable in
the state tree. Presets as starting points:

- **Banded detail**: spacefill near, cartoon in the middle, a surface far, crossfaded at the ends (Automatic Detail at
  mesoscale).
- **Overlay**: a cartoon under a transparent surface at every distance.
- **One layer**: the list as today, the baseline for costs.

What it is for: to see where effects seam (a band's ends, a surface over a cartoon), flicker or leave copies out, and
what each costs on and off the store, on the representative packs (`isg_mature`, `yeast_atoms_3x3x3`, the yeast cell:
[sources](../../sources/README.md#test-data)). Its findings are the next gate's questions.

## Candidates

What the testbed may call for, from `packages/graphics/TODO.md` and the review of the earlier plan. A gate picks some
into a stage; the rest stay in the TODO.

- **Bands that meet** (Banded detail):
  - two representations' band by one distance: off the store each fragment takes its own (`fadeLod`), so a surface
    over a cartoon splits a few Å off;
  - a moving copy's spread factor keyed by placement re-rolls and flickers inside a band: a stable id the copy keeps
    in every object that draws it;
  - the band details: the sphere raster's off-store band, off-store bands not clamped, `fadeMode` dropped by
    `cutMeshLodLevels` and `conformLodLevels`;
  - an object's own distance range set without an update (`lod` to `uLod` by a setter): bands dragged live.
- **Several representations on the store**: what two representations of a list need made once (the earlier SOURCE:
  one store for several representations, its poses once); one coarse base a share; a page moved in place; marking
  the marked copies alone. Asked again only if the testbed's costs call for it.
- **Far out**: a sphere target's far level of one sphere a copy; a copy drawn once by the visuals far out (the earlier
  MERGE), inside an object that draws it.
- **Size between visuals**: a visual hidden or past its range giving its area to the others (the earlier COUPLE); a
  stage's fallback never unmade (`drawnStage` ignored), which such a correction depends on.
- **Colour across visuals**: a colour by a data column a copy, one read every kind does; the tint by the first
  target's level (`uLodIndex`).
- **Cost**: spacefill on the store at about 100 ms a frame against 15 off it, profiled before a store carries more
  visuals.

**Levels of color** (the author's; a slice of its own, decided at GATE 2, not a stage here): a copy's coloring by distance or size on screen as its
geometry has levels (element, then residue or chain, then the list's), blended across, the same in every kind; the
element colors by radius (`SiteColorParams`) are its first case, for spheres alone.

- **Asked for: one metric controls both**, which visual shows and how it is colored, so a color change can be set
  before, at or after a hand-over and stays there on any canvas, field of view and zoom.
- Today three: a visual's range (`lod`) in Å from the camera plane, the same on any canvas; its own levels of detail
  (`lodTolerance`) in pixels of error; element colors in pixels of an atom's radius on screen, so by the canvas's height,
  field of view and the atom's size too.
- **Open, the author's**: the metric. Distance (Å) is what hand-overs have, and keeps a view's look on any canvas; size
  on screen (pixels an Å covers, not an atom's own radius) follows the zoom, the canvas and an orthographic camera,
  where distance says nothing. Either way one value a copy, so its visuals and colors change together.

## The designs

| Design | Lanes |
|---|---|
| this plan's COMPOSE section (into `_spec/levels-of-detail.md` when built) | COMPOSE |
| none for TESTBED (a temporary action) | TESTBED |
| [drafts/copy-visuals.md](drafts/copy-visuals.md) for the candidates on the store, far out and in size | picked at a gate |

## How this work runs

- The graphics instance's lighter loop: gates decide direction, one review a lane, short records.
- TESTBED first, then GATE 0 on what it shows; each later stage's items are picked at the gate before it.

## Done when

- COMPOSE: layers to bands and back (quick, every hand-over and overlay case); the frame check by flat colours (Dawn,
  on and off the store, every target kind); Automatic Detail written through it, its look unchanged.
- TESTBED: the action in the viewer with its three presets, on and off the store, on the representative packs;
  images of each preset near, middle and whole at the default pixel size; a frame's cost a preset, on and off.
- The candidates a gate picks: each its own Done-when, written at that gate.
- `_spec/` sections the picked items move updated; the checks pass.

## Stage 1 (picked at GATE 0)

The effects: Banded detail and Overlay. Sharing stays aside; COMPOSE stays where it is; the testbed's life decided at
FINALIZE.

- **CULL**: a layer past its band costs nothing to draw, on and off the store, every target kind. The store's cull
  takes the object's band with a member's stages (a stage drawn at no distance in the band: none); the resident
  surfaces' levels clamp their ranges by it. Done when: a Dawn test counts a layer's drawn copies (or its cull's
  output) at zero wholly past its band and unchanged inside it, on and off the store, every kind; the testbed's
  out-of-band layer adds under 1 ms on `yeast_atoms_3x3x3`.
- **MEET**: two representations handing over by one distance fade together, not each fragment by its own depth.
  Done when: the frame check's hand-over between two kinds (cartoon to Gaussian surface) leaves no seam wider than a
  pixel, on and off the store.
- **BUILD**: the store's surface build profiled on `yeast_atoms_3x3x3`. Done when: the profile recorded, its largest
  cost cut or set aside by the author.
- **RESET**: the camera kept when the store is switched on. Done when: the list's bounds the same on and off the
  store (a quick or Dawn test), the camera unmoved in the testbed.

## Stage 2 (picked at GATE 1)

The rule (the author): on and off the store comparable cost and the same features. The effects next: Overlay on the
store, color and size alike across a list's layers. Sharing stays aside; the testbed's life decided at FINALIZE; the
far level of one sphere a copy, page requests by a layer's band and coarse models' radii kept as candidates.

- **PARITY**: close on the store as off it. Profiled first: a Gaussian layer alone close on `yeast_atoms_3x3x3` 59.5 ms
  on the store against 16.4 off it, Banded 128 against 28–31 (over its layers' sum). Done when: each of the testbed's
  layers alone and Banded close within about 1.5 times their cost off the store (or the author's word on what is
  left); the features each path has and the other lacks listed, and closed or set aside by the author.
- **OVERLAY**: a cartoon under a transparent surface on the store as off it. Done when: its image the same on and off
  the store, its cost comparable.
- **ALIKE**: a list's layers colored and sized alike (one theme over its layers, a copy's size the same in every
  kind). Done when: the testbed's Banded with the list's theme shows no change of color or size across a hand-over,
  on and off the store.

## Gate 0 (after TESTBED)

1. **Which effects next**: the presets the author wants to work (Banded detail, Overlay, others the testbed shows).
2. **Which candidates**: the items the effects call for, into Stage 1.
3. **Sharing**: still set aside, or asked again by the testbed's costs. **Recommended**: set aside unless a preset
   costs well over its layers' sum.
4. **COMPOSE's home**: the bands and mirror in graphics, the layers' helper in the plugin. **Recommended**: yes.
5. **The testbed's life**: temporary, removed at FINALIZE; or kept as a preset of the viewer. **Recommended**: decided
   at FINALIZE.

## Testing strategy

COMPOSE: quick, bands to `lod` and the mirror's shares; Dawn, the flat-colour frame check on and off the store, short
per file. TESTBED: by eye and by the stats overlay, a quick test only that the action builds its layers. Picked items: their own, as the lanes' briefs say.

## Stages and lanes

### Stage 0: the testbed

- **COMPOSE** (by the orchestrator, strong): the API, its mirror, the frame check; what it finds wrong in today's
  bands (a hole, a double, a kind that ignores its band) fixed or listed for Gate 0.
- **TESTBED** (by the orchestrator, strong): the action on COMPOSE, its presets, the first images and costs.
- `loop.md` filled; GATE 0.

### Stage 1 and after

- Items picked at each gate from the candidates; briefs written then. GATE 1, and further gates as the author sets.

### Last stage

- GATE: last; FINALIZE.

## Measurements

| What | Path and test | Budget | Stage |
|---|---|---|---|
| a frame a preset, on and off the store | the testbed on the representative packs, the stats overlay | none: read at Gate 0 | 0 |

## Hot files (the orchestrator's only)

`pnpm-lock.yaml`, `packages/*/package.json`, `.v6/changelogs/`, `packages/graphics/TODO.md`, this work folder.

## Known risks

- Several representations of one list may not draw together on the store (an object a store, the first member's
  ranges): the testbed finds out first.
- A temporary action outlives its slice: FINALIZE decides it.

## Out of scope

Levels and stages of one representation (`slice-9`); structure representations off particle lists; coarse models'
radii (the model layer).

## Briefs to write

None before GATE 0: COMPOSE and TESTBED are the orchestrator's; the picked items' briefs at their gate.
