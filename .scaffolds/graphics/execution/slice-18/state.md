# State: slice-18

Branch: that of `slice-17`, on whose trace it builds; not published

## Where it stands

Stage 1 of the [plan](plan.md) is built, on both backends, and on by default (`shadowEnable`); the dark line that
`slice-17` left where atoms meet is fixed. After it, asked for by the author: reflected light that is no longer too
dark, a march of the rays that finds thin things, and the failures fixed that the independent review found. The rules
are in section 4 of `packages/graphics/_spec/effects.md`, the figures in [findings.md](findings.md), what the work
taught in [foldback.md](foldback.md), the changelog's entries in `.changelogs/unreleased/illumination-fixes.md`, the
open items in `packages/graphics/TODO.md` ("Illumination", "Effects"). Nothing has run in CI.

## Next

Nothing planned: the work ends without stages 2 to 4. Reflections (stages 3 and 4) would be a work of their own, its
design first.

## Verify

As `slice-17`'s [state.md](../slice-17/state.md) says. New in `webgpu-illumination` and `webgl-illumination`: the
contact of atoms, a coarse mesh, each light on a surface, also from behind something far off and of strong lights, atoms
standing apart, and reflected light, all against exact light, and the cells of the march; in `webgpu-image-tiles`: a
tiled image with the lights' shadows.

Closed: records/slice-18/light-by-its-own-rays.md
