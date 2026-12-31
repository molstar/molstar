# slice-26: illumination close to the spheres of a large model

## Asked

1. "illumination is slow with spheres at mesoscale size especially when close - analyze and plan performance
   improvements"; "the combined sphere illu perf work should be done as a slice".
2. "Revisiting the automatic adjustment should be a separate step in the slice", "Along with general quality settings":
   it "needs to work for smaller models and for weaker gpus", and a view at rest is taken over "without a hitch".
3. "Prototype it", "Finish it", of the thickness culled from behind; "Using the density grid should be optional".
4. Of the light close up: "These all look wrong to me. First and last seem too dark"; "Try the density grid"; "finish it
   with the thickness as its own setting"; "We should take material density into account".
5. "close the slice".

## Decided

- The sphere raster draws what illumination traces too, with no new param: as recommended.
  `packages/graphics/_spec/sphere-raster.md`, section 4; the specs named below are beside it.
- The quality goes by the GPU's time, and the canvas's loop waits for the GPU; no new setting, no default changed: as
  recommended. `effects.md`, section 4, `canvas.md`, section 1.
- One pixel in four traced in a turn where a GPU is too slow for all, by a rule, not for spheres alone: the author, on
  videos and stills.
- `thicknessMode` stays `auto`; a fixed thickness for large models, and one limited by a ray's reach, not taken: the
  author.
- Rays dimmed behind what is in front by the density grid, `frontThickness` its setting, scaled by the material's
  `density`, 0.5 for particle targets and a fifth for cartoons and balls & sticks: the author. `effects.md`, section 4.
- `hiZ.occluderGrid` turns the grid off for the culling and the light: the author. `canvas.md`, section 1.

## Delivered

RTX 4070 Ti, WebGPU, 2560 × 1440, a turning frame, unless a row says otherwise.

| Item | What | Commits | Verified by |
|---|---|---|---|
| Marking | by the depth of what was traced, the scene not drawn again | `35a92a0ac`, `693a65f9d` | hovered as fast as not (132 to 93 ms); marks as by the depth pass in seven views on both backends |
| The raster | the tracing input and the thickness by it | `7609a9d52`, `340eca7bf`, `2bca64bf8` | the plan's budgets: 45, 79 and 74 to 19, 33 and 30 ms at zoom 0.3, 0.1 and 0.03; held against the impostors in 29 views |
| The quality | by the GPU's time, at most two frames unfinished | `7d3b2f0ab` | the first move shown after 88 ms for 109 to 422; a small GPU's moves 280 ms late for 672 to 785 |
| One pixel in four | in a turn on a small GPU, both backends | `bb74e7aca` | spacefill 111 to 60 ms, a cartoon 42 to 25 (1920 × 1080); 6,300 made up spins |
| Culled from behind | the thickness, on and off the page store | `d09559ea9` | a yeast cell 76 to 42 ms, four of it 690 to 75; the same image in 38 views |
| Light by the density grid | no thickness drawn where there is a grid | `84c4fb0eb` | against rays cast at the atoms, five views, levels of 255: 16.0 to 11.3 by rays of 256 Å, 13.2 to 12.2 by rays of any length; the yeast cell as spacefill 77 to 35 ms |

At the close, with the display's sync off, illumination takes 7 to 8 ms a frame more than none on the packed synapse,
9 to 12 on the yeast cell, 3 to 9 on four of it.

Of the code as committed: in the quick and medium lanes of the whole workspace 27,115 tests pass and 15 fail, 14 of them
on Windows whatever the change, one of Seq\* that passes alone; of the heavy lane three time bounds of Seq\* and
Struct\* are missed alone too, in code the work did not touch. The WebGPU suite, 1,258 tests, passes but for one that
failed once and passed six times after; the native GL tests, 1,858, and the whole browser suite on WebGL1, WebGL2 and
WebGPU pass. `canvas3d.ts` grew by 80 lines past a limit it was over before.

## Cost

Outside the scaffold 91 files, some 5,200 lines added and 1,050 deleted, 2,730 of the added ones tests. The viewer's
script is 26 kB larger. No lanes; eight reviews by agents that wrote none of it. Hours were not counted.

## Learned

- Today's picture was the measure of two steps until the author said that it looked wrong. Held against light cast at
  the atoms, it was: too dark in the depth.
- That reference first had the renderer's own reach of a ray, and showed a gain of 4.7 levels; without it 1.0.
- The display's sync was on where times were read, twice, and hid what fast frames take; the author asked, both times.
- The largest packs were looked at last, and their time was elsewhere than in the plan: hence the culling from behind.
- The fold-back: merged, its two rules: a reference shares no limit with what is judged; the display's sync is named,
  and off where it could show.

## Left open

In `packages/graphics/TODO.md`, "Illumination" and "WebGPU backend": wide views still too bright; no light by the grid
on WebGL or without a grid; the culling, half of what is left on the largest packs; an image on WebGL that varies from
run to run. The commits are on the work's branch alone and have not run in CI.
