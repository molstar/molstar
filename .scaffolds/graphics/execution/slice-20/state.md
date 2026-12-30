# State: slice-20

Branch: that of `slice-17` to `slice-19`, on whose trace it builds; not published

## Where it stands

Stages 1 and 2 of the [plan](plan.md) are built on both backends: `studio` and `sky`, the skybox or panorama shown and
a panorama's file, as light by the normal and mirrored, with illumination and without. The rules are in
`packages/graphics/_spec/environment.md`, what is open in
`packages/graphics/TODO.md` ("Environment light"), the changelog's entry in
`.changelogs/unreleased/illumination-fixes.md`. The classic viewer has the setting by itself, as a param of the
renderer.

The figures, what departs from the plan, what was found on the way and what the independent review found, all of it
fixed, are in [findings.md](findings.md).

## Next

Nothing. Stage 3: Struct\* has the setting in its Lighting section, the rooms, the
background and an image, whose address is read with the rights of whoever named it, as the background's
(`packages/struct/plugin/_spec/security.md`). There is no ready-made look that uses a room: the author decided against
one, the figures are in the [plan](plan.md). Nothing has run in CI.

## Verify

`environment-light.test.ts`, `environment-image.test.ts` and `program-cache.test.ts` in
`packages/graphics/src/gl/_test/`, `environment-images.test.ts` in `canvas3d/_test/`, `panorama.test.ts` in
`canvas3d/passes/_test/`, `hdr.test.ts` in `packages/io/src/reader/_test/`, `webgl-room-light` and
`webgpu-room-light` in `packages/engine/headless/src/_test/`, the browser cases under `renderer/environment/`. In
Struct\*, `light-images.test.ts` in `features/mvs/_test/` and "an image picked as a file" in `features/canvas/_test/`.

Closed: records/slice-20/light-from-an-environment.md
