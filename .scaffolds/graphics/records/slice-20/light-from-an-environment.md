# slice-20: light from an environment

## Asked

1. "Plan general env map support, not just for illumination", after a metal had nothing to mirror.
2. "Commit, then build the rooms", with the plan's recommendations for the rest.
3. "Adjust rooms first. Explain images as light", on the pictures lit by a room alone; then "Commit, then build images
   as light" and, for image files in Struct\*, "Add them".
4. "Independent review"; then the small leftovers: no delay when a room is first turned on, a panorama behind the scene.
5. "Just note it", of a panorama brighter than white; "None", of ready-made looks with a room; "Close"; "Add and
   commit", of the fold-back's rule.

## Decided

- The room is a factor on the ambient light, its mean 1, off by default: as recommended. Its rules are in
  `packages/graphics/_spec/environment.md`, all that follows too where no other place is named.
- Rooms fixed to the camera, images to the scene and gray at first; gloss mirrors as metal does: as recommended.
- No hard edge in a room, a horizon or a lamp's: the author, on the pictures.
- Images as light, and an address read with the rights of whoever named it: the author; `packages/struct/plugin/_spec/`,
  `security.md`.
- Under illumination a bounce gets the room's light by its normal, not by the direction of its ray: by measurement, less
  noise for an error of 2 levels at most.
- No ready-made look with a room: the author, against two that were recommended (Glossy, Metallic).
- Not built, by the author: rays for what a metal mirrors of its neighbors ("Not sure if it is worth it"), a panorama
  brighter than white on an HDR screen. Both are in `packages/graphics/TODO.md`.

## Delivered

Levels of 255, on WebGPU and WebGL alike where a row does not say otherwise.

| Item | What | Commits | Verified by |
|---|---|---|---|
| Rooms | `renderer.environment`, `studio` and `sky`; light by the normal in nine numbers a color, a cube texture for what is mirrored; with illumination and without | `98db2d4a3`, `fb86282cb` | a ball lit by a room alone against the room itself: matte off by 1.3, an even light by 13.3; metal 0.5 and 11.0; tests on both backends |
| Images | the skybox shown, a panorama's file (JPEG, PNG, `.hdr`), filtered between frames | `b022641a5` | the same test: matte 0.7 for 15.2, metal 0.3 for 4.7; a sun of half of all light off by 0.02 of its peak, 0.8 to 13 without `takeLamps` |
| Struct\* | the setting in its Lighting section; who may read an image's address | `b022641a5`, `742cc7715` | tests of who may read what; in Chrome, a session with a picked file kept and opened again |
| The review's findings | eleven, in drawing, loading and read rights | `742cc7715` | each run again first; a test of each that fails without its fix, but one that is measured |
| A room's first light | made between frames | `edf237c83` | the longest block with 1cbs loaded: 83 to 86 ms, now 28 to 30 (WebGPU) |
| A panorama behind the scene | made into a skybox's faces | `edf237c83` | its colors by the direction seen, off by 0.4 |
| Found on the way | a WebGL program compiled by later defines; an emitter ended at white under illumination with tone mapping; a picked file lost by Struct\*'s look | `98db2d4a3`, `b022641a5` | a test each |

Off, images are the same to the bit and take the same time. On, a turning frame at 1920 × 1080 on an integrated GPU
(WebGPU): spacefill 16.4 ms, now 21.2, its budget of 20.5 missed; a cartoon 2.9 and 3.6, of 3.5.

At the close, the code as committed: in the quick lane of the whole workspace 25746 tests pass, 13 fail on Windows for
its paths, and two waits ran out beside another run and pass alone; the whole browser suite, 1414 of 1415 cases
on WebGL1, WebGL2 and WebGPU, the other WebGPU's bloom, which fails now and then and passed three times alone.

## Cost

About 5 hours by the commits, the author's waits among them; no lanes but two agents for the review. Outside the
scaffold 104 files, 4876 lines added and 390 deleted, 2189 of the added ones tests.

## Learned

- A room seen alone, at full strength, showed what a scene with lamps had hidden: the horizon as a line on every atom.
- The review found eleven defects after tests against exact light had passed: they lay beside what was tested (what
  ignores light, caps, headsets, slow loads, who may read).
- Two commits broke tests of what they reached and had not run: `slice-19` the HDR chain, the first of this slice three
  of Struct\*'s. The fold-back's rule for it is merged ("Add and commit").

## Left open

In `packages/graphics/TODO.md`, "Environment light" and "Illumination": glass does not mirror a room; the time on a
small GPU; metal and its neighbors; a panorama brighter than white; nothing tried in a headset. In
`packages/struct/TODO.md`: a story loaded with no canvas attached. The commits are on the work's branch alone and have not run in CI.
