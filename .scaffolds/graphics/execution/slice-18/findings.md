# Findings: slice-18

Errors and times as in [plan.md](plan.md), Measurements. "Before" is the last commit of `slice-17`, from the row on
reflected light on the commit before the row's own.

## Lanes and gates

| Item | Commit | What it found | Proof | Left |
|---|---|---|---|---|
| The dark line where atoms meet | `8c06c7180` | It was the plane of the surface a ray leaves, laid over the other atom's texels too. A hit near the start has to be one along the plane of the surface read as well. Asked at hits alone it takes 3–9% less time than at every step, for the same image. | Beside a contact, the light that arrives less the exact: mean −0.054 without the rule, 0.002 with it, the darkest pixel −0.28 and −0.07 (both backends). A ligand: 0.75 of the light before, 0.81 after, 0.82 exact | right behind an outline it stays slightly dark: the thickness, inherent |
| Dark facets of coarse meshes, found on the way | `8c06c7180` | Rays left the smooth surface of the normals and ran into the flat facets beside it: without the lights' shadows, and far more with them. They leave the facet that the depths show now. Older than `slice-17`, whose first fix had halved it. | An atom of 20 triangles, without shadows, darker than with nothing around: by 24.9 levels before `slice-17`, 13.3 after it, 0.1 now. Light at contacts and against exact light: unchanged | under 1% of its pixels, at its outline, up to 27 levels |
| LIGHTS | `8c06c7180` | As planned: the ambient light's part in the shaded input's alpha, a ray toward each light, on both backends. Bloom had read that alpha as coverage. | Whole molecule 37.3 to 17.1, close up 8.2 to 4.9 (mean error −25.7 to −11.1, +2.7 to +0.4). Each light on two atoms against exact light: 0.9 of 255, both backends. With `shadowEnable` off, 12 images with the trace of before are identical to the bit | the budget of time is passed, the row below |
| Dark patches on a large cartoon, seen in the pictures | `8c06c7180` | A pixel's rays toward a light run alike, and in the same steps all jump over the same ribbon. Their steps are moved at random now, at no measurable cost. The rays that bounce gain nothing by it. | Of the pixels behind a far atom, half were lit in full by the same steps, none now (both backends). A cartoon turning, against its image at rest: 5.4 to 3.9 | the shadow of a thin ribbon stays too light, the open item on steps |
| The time | `8c06c7180` | The contact and the facet, not in the prototype the budget came from, take 2 to 12% without shadows, and shadow rays need them too. Without the contact's rule they take 0.13 ms less, and the dark line is back in the shadows. | The table under Times | taken with the default, below |
| Several lights | `8c06c7180` | Three cost 0.25 ms more than one (spacefill, turning): all are traced, none is picked. | The table under Times | none |
| Reflected light too dark | `069341bf4` | A bounced ray went on from where the search for the hit ended, as often beneath the surface, which then blocked it. It starts on the surface the depth has, on its back where the surface is met from behind. The denoise's threshold falls faster with the rays since (`getDenoiseTolerance`): there is more light to blur. | Against exact light: spacefill 14.6 to 8.9, surface 16.8 to 9.7 (mean −9.9 to −2.6, −10.8 to −4.5). In a bowl of atoms 2.7 of 255 without it, 0.4 with it | cartoons gained nothing: light through ribbons, the row below |
| Rays slip past thin things | `069341bf4` | Steps at even places jump over ribbons, and finer steps cost four times as much. The way of a ray is cut into stretches, those that may hit something are found by cells of the depth, and the same number of looks goes to these. | The table under Thin things | cartoons are still too bright: 3 levels at rest, 9 turning |
| The review, of the trace | none | Three failures, one of them older: the next three rows; and what the tests left out: three tests more. | each run again by the orchestrator | none |
| Very wide images blank | `ade0dc811` | The texture of `TraceRanges` was up to 20 texels wider than the depth, from 16380 on more than a device allows: nothing drawn on WebGPU, on WebGL the cells lost. The levels from the second on are below each other now, beside the first. | an image 16384 wide is drawn on both backends; at 480 × 360 the image is identical to the bit | none |
| Hits thrown away | `ade0dc811` | A hit counted as none where its texel is background: a look reads one surface for 2 × 2 pixels, and the search for the hit may end past an edge. Then the look's own place counts, and there the cell's surface. It takes 5 to 8% of the trace's time, judging the texel at every hit, as the review proposed, 9 to 12%; with the cells laid out anew the trace is as fast as before, but for a cartoon turning, 6% slower (WebGPU). | Of the first rays' hits lost: cartoon 16% at rest, 9% by 12 looks, spacefill 1%; none now. 25 atoms apart 13 levels too bright, now 6, and what they reflect 7 too dark, now 3 | a cartoon's image is no nearer to exact light, 9.6 and 9.7 |
| Several strong lights | `ade0dc811` | Older. A shadow was taken of a shading that is cut off at the most that can be shown. It is cut off after the shadows now, by ray. | Three lights of intensity 1: 8% of the values by more than 20 levels, now 1%, at most 101 and 52, the mean −4.1 and +0.3; three of 0.6: 2% and none | what each ray finds is cut off, not what all of a pixel do |
| WebGL's texture reads, found on the way | `ade0dc811` | The fixes took nothing on WebGPU but 4 to 39% on WebGL. Direct3D's compiler takes a read by derivatives (`texture2D`) out of its branch, so all are made; read at the one level there is, they stay in it. As slow before `slice-17`. | 1920 × 1080 in Chrome: the table under Times. Spacefill and cartoon are identical to the bit, on WebGL1 and WebGL2 | the program compiles 0.3 s longer, once |

## Thin things

Against exact light, a grey structure, WebGPU, in levels of 255: the mean error, in brackets the root mean square. The
steps before are 16 turning and 32 at rest, the looks now 12 and 32; both with the reflected light corrected, now with
the hits beside an outline kept as well.

| | Light that arrives, before | Now | All light, before | Now |
|---|---|---|---|---|
| Cartoon, turning | +14.6 (23.1) | +8.8 (16.0) | +5.2 (14.1) | +3.5 (10.8) |
| Cartoon, at rest | +12.5 (20.3) | +2.9 (11.7) | +4.7 (12.6) | +2.0 (9.7) |
| Spacefill, turning | +1.9 (7.4) | −1.0 (5.9) | +1.7 (10.1) | +1.0 (8.4) |
| Spacefill, at rest | −0.6 (6.1) | −2.0 (6.3) | −2.6 (8.9) | −0.4 (8.4) |
| Surface, turning | +2.0 (7.2) | −0.6 (6.1) | −2.3 (8.7) | −2.3 (7.9) |
| Surface, at rest | −0.3 (6.2) | −1.6 (6.5) | −4.5 (9.7) | −2.9 (8.5) |

- **Many steps are no truth to measure against**: with 2048 even ones reflected light was as much too dark as with 512.
  Exact light is of paths cast at the triangles and spheres themselves. What is left of a cartoon close up (11 levels
  too bright at rest) is mostly from things outside the image.
- **Memory**: the cells are 7.4 bytes a pixel at 1920 × 1080 (15 MB).
- **WebGL**: the trace's program takes more than twice as long to compile in a browser, 0.85 s without the lights'
  shadows and 1.8 s with them, but once for all qualities: on WebGL1 each had its own.
- **Tiles of an image**: rays past the tile are looked at elsewhere than in the whole frame. By default 0.1% of
  the pixels are off by more than 2 levels, 0.3% with the lights' shadows, by the noise; there is no seam.

## Times

The trace on WebGPU, 1920 × 1080, in ms: before, after stage 1, and that with the shadows of one light and of three; in
brackets what `shadowEnable` took before.

| | Before | After | One light | Three lights |
|---|---|---|---|---|
| Spacefill, turning (a ray a pixel) | 0.52 | 0.58 | 0.89 (0.68) | 1.14 |
| Spacefill, at rest (4 rays) | 4.2 | 4.5 | 6.7 (5.3) | 8.4 |
| Cartoon, turning | 0.25 | 0.26 | 0.39 (0.33) | 0.53 |
| Cartoon, at rest | 1.6 | 1.6 | 2.6 (2.2) | 3.6 |

The same since rays find thin things and none of their hits is thrown away, with the cells (0.05 ms, once for an image
that rests):

| | No shadows | One light | Three lights |
|---|---|---|---|
| Spacefill, turning | 0.64 | 0.81 | 1.37 |
| Spacefill, at rest | 3.3 | 4.4 | 8.2 |
| Cartoon, turning | 0.31 | 0.40 | 0.67 |
| Cartoon, at rest | 1.5 | 2.2 | 4.2 |

On WebGL in a browser, one light, the trace alone, turning and at rest: after stage 1, with rays that find thin things,
and with its textures read at their one level.

| | WebGL2: stage 1 | Thin things | Now | WebGL1: thin things | Now |
|---|---|---|---|---|---|
| Spacefill | 2.0, 18.9 | 1.5, 9.9 | 0.9, 5.4 | 2.0, 13.1 | 1.0, 5.7 |
| Cartoon | 0.8, 8.0 | 0.7, 4.9 | 0.5, 2.5 | 0.7, 6.8 | 0.5, 3.1 |

After stage 1, all passes of a frame, the spacefill turning: 1.24, 1.30, 1.60, 1.89. On WebGL the whole frame by the
clock, turning: spacefill 2.2, 2.5 and 4.3 (3.5), cartoon 0.9, 1.1 and 1.9 (1.4). Rays four times as long (1024 Å) take
no longer.

## Tried and cut

- For the shadow rays: no refinement of the hit (0.5% faster), none where the ambient light is 98% of the shading
  (nothing), fewer reads for a branch more (3–10% slower), the march as a near and a far loop (25–60% slower).
- The facet by the neighbors nearer in depth: a contact then takes the other atom's plane (0.010 off in place of 0.002).
- For thin things: even steps placed better (10 to 25% slower, 12 to 10 levels), looks at the full depth in place of the
  first cells' texel (32 to 43% slower, no nearer to exact light), the nearest texel of a cell or its first one (darker
  along surfaces, by 3 levels where the structure is small on screen), one or two first looks in place of three (light
  past small neighbors, by up to 20 levels), a call of the march for all bounces on WebGPU (12% slower).

## Open items

All carried to `packages/graphics/TODO.md` at the close.

- **thin things**: a cartoon that turns is still 9 levels too bright by the light that arrives, one at rest 3. More
  looks while turning are the cheap try, for a quarter more time.
- **polish, older**: on WebGL the other effects' shaders read by derivatives too, in loops (shadows, depth of field,
  ambient occlusion). Whether reads at an explicit level make them faster as well is not measured.
- **polish**: turning, the denoise blurs the shadows' edges, and their noise is in the image. Turning against at rest,
  without and with them: cartoon 3.0 and 3.9, spacefill 5.2 and 5.4, surface 5.1 and 5.3; at rest against traced long:
  1.0 and 1.1, 1.5 and 1.5, 1.2 and 1.2. A channel of their own in the denoise is another target. `denoiseTolerance`'s
  upper end, 2, was chosen without them: with them 1.5 leaves 1 to 7% less error while turning, without them the same.

## Decided by the author

- "Your pick", to: fix the dark line, then stage 1. Taken as Gate 0's recommended answers: stage 1, then the pictures;
  `shadowEnable` turns it on in place of what it did; `shadowThickness` 0; on by default only if the pictures convince.
- "Switch on", to: on by default, or off as it was. After pictures of small and large structures, at rest and turning,
  and told that it is over the budget of time. Packed atoms and surfaces are brighter by it, by 7 to 10 levels, cartoons
  hardly change, and the lights' shadows move over a molecule as it turns. Saved states keep theirs.
- "fix all six", to: the failures that the review found here and in `slice-17`, all but the hits thrown away, or the
  wide images and the renamed param alone. Told that the hits take 5 to 8% more time to keep.
- "both, reflected light first", to: correct the reflected light, build a march that cannot skip thin ribbons, or both.
  Told that the march is only shown, not built, if tracing gets over a quarter slower: with one light it did not.
- "close slice-17 and slice-18", to Gate 1 and the last one: the work ends without stages 2 to 4, as recommended in
  the question below.

## Question for Gate 1

1. **Stage 2** (the same where rays hit). Recommended: no, it takes off a seventh of the error left for more than
   stage 1 costs. Stages 3 and 4 only for reflections, with the environment they need.
