# State: slice-29

Branch: `claude/volume-isosurface-lod-e3d5fd`, holds `master` at `f22442cf1`. Local, nothing pushed.

## Where it stands

Closed: every gate, the author's looks. Every stage is built, reviewed by agents that did not write it, its findings
fixed, the fixes reviewed too. The figures are in [drafts/trial.md](drafts/trial.md), the rules in the specs named here.

- **Copies** (stage 1: GRIDS, FAR, TARGETS): isosurfaces and dots of particle lists by each copy's size, on the page
  store and off it; an isosurface ends in an octahedron, dots thin to about 700 a copy (`levels-of-detail.md`, section
  6). With it, a solid interior's caps are of the copies a plane cuts alone, told apart by the GPU's cull, and a target's
  surfaces are drawn on while its new ones are made (`particle-store.md`).
- **Direct volumes** (stage 2: RAYS): levels of averaged opacity and color, a placeholder from the first frame
  (`levels-of-detail.md`, section 11).
- **Alone** (stage 3: SURFACES, DOTS): an isosurface's levels, off by default; a volume's own dots by a measured size
  (sections 7 and 12). A wireframe's levels are cut.
- **Gates**: 1, copies first, an isosurface alone at full detail by default; 2, the tolerance of copies stays 4 pixels;
  3, "dvr looks good"; the look at stage 3, "all good" ([plan.md](plan.md)).
- **Checks of the last gate**: the quick, medium and WebGPU lanes, the heavy tests of graphics, engine and `tests` and
  the heavy WebGPU ones pass on the code as it is; every visual case on WebGL2, WebGL1 and WebGPU passed before the last
  review's fixes, those of geometry after them too.
- **Budgets** met, but for one that had no reason of its own.

Known and left: the store draws no volumes scaled by radius; a volume one point thick is its octahedron alone; a fill
value such as 1e30 spoils the means; what else is open is in `packages/graphics/TODO.md`.

## Next

Nothing. The [fold-back](foldback.md)'s two rules are merged; what is open is in `packages/graphics/TODO.md`.

Closed: records/slice-29/volumes-by-distance.md
