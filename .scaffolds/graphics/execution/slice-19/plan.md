# Plan: slice-19

Work id `slice-19` (`slice-14` to `slice-16` are taken by work not on `master` yet). **The two questions that
`slice-17` left undecided**: an emissive object's light counts twice with illumination, and ambient occlusion takes a
wrong surface direction at a canvas's edge. Asked by the author: "Plan the undecided emission and occlusion issues".
Written before Gate 0, on prototypes outside the repository, WebGPU alone; what was built after it is in
[state.md](state.md).

Before it: `slice-17` and `slice-18`, closed. After it: nothing waits for it.

## The answer in short

| | Recommended | Takes | Worth |
|---|---|---|---|
| Emission of the emitter itself | count it once | a line in each compose, the clamp of the shaded input; no memory | illumination on or off, an emitter with nothing before it looks the same |
| What an emitter throws on others | the author's choice: doubled as today (a look), or once (as exact light) | one factor in each trace | near exact light, or a stronger glow |
| Occlusion's direction at the edge | leave it, drop the item | nothing | the fix gives no smaller error |

The second row's factor may be on purpose, so nothing is recommended against it: only the author knows.

## What the prototypes showed

### Emission

The shaded input holds the emission already; the compose adds it again (`getLit`), without the exposure. Red, green and
blue of the emitter's pixels, 0–255:

| | A lone sphere, emissive 0.25 | A ligand in its cartoon, emissive 0.5 |
|---|---|---|
| Illumination off | 168, 77, 35 | 212, 102, 52 |
| Today | 208, 95, 43 | 229, 111, 55 |
| The compose adds none | 168, 77, 35 | 163, 76, 40 |
| The compose adds what the occlusion took | 168, 77, 35 | 191, 89, 46 |

- **The last is right**: `light.a * shaded + (light.rgb + (1 - light.a) * emissive) * color`. What covers a surface dims
  the light that falls on it, not the light it gives off. With none added, the ligand's own glow is dimmed too.
- Taking the emission out of the shaded input gives the same picture, but bloom by luminosity loses its seed (off by 4.2
  levels) and the emission misses the exposure (1.8).
- The shaded input is clamped at 1, so in linear light an emitter would lose what it has above white (the largest red
  3.45 against 3.95). The clamp at `1 + emissive` keeps it, where the input is half-float already.
- What is left with tone mapping or bloom by luminosity where the input is 8 bits: at most 0.5 levels. A half-float
  input there takes it to 0.0 for about 16 MB at 1920 × 1080: not worth it.

What an emitter throws on others, two atoms side by side, against the exact share of rays that meet the emitter:

| | Light on the neighbor, exact = 1 |
|---|---|
| Today (`* 2.0` in the trace) | 1.79 to 1.82 |
| Once | 0.89 to 0.91 |

- The tenth missing is the march's: it finds 0.89 to 0.90 of the rays that meet the emitter.
- Beside the glowing ligand it changes 9.5% of the pixels by more than 2 levels, by 6 on average.
- With every atom at emissive 0.25, counting the emitter once changes 66% of the pixels by more than 2 levels, 16 on
  average; what they throw on each other once, 31% more by 10.

### Occlusion

At the outermost pixel the neighbor past the edge reads as the pixel itself, so that side seems flat and is always
taken. The fix, "a side past the edge is none", as the trace has it (`getFacetNormal`), against the same pixels in the
middle of a view that reaches 640 pixels further; root mean square, levels of 255, 33 cases (atoms, surface, cartoon,
at several zooms, drawn at all four edges; the default distance, 5 Å and multi-scale):

| The outer 8 pixels | Left | Top | Right | Bottom |
|---|---|---|---|---|
| Today | 4.60 | 6.23 | 5.77 | 5.75 |
| With the fix | 4.92 | 6.38 | 5.77 | 5.78 |

- **The fix is no gain**: at the left edge 7 cases get better and 21 worse. The larger error there is that samples past
  the edge read the edge's depth; today's wrong direction seems to make up for a part of it. The earlier figure (2.6 to
  1.7) was one view against a frame a little larger.
- By eye: at the worst place found, seven times enlarged, a strip 3 to 5 pixels wide a little too bright, gone with the
  fix. At its own size it is hard to see.
- Samples past the edge counted as open, half or by distance: worse in nearly every case, up to 28 at the top edge.
- **What helps is there already**, for images: the guard band. The outer 8 pixels at `auto` instead of `off`: atoms 5.4
  to 3.5, cartoon 4.2 to 1.7, surface 4.1 to 3.0; an image of 1920 × 1080 at 4 samples then takes 18 to 21 ms instead
  of 10 to 14. It is off by default so that an image matches its canvas, and the canvas has none: the author's
  decisions, not opened again here.

## Done when

- An emitter with nothing before it has the same color with illumination on and off, at any exposure, by a test on each
  backend; one that is covered keeps its own glow.
- What an emitter throws on a neighbor is what the author chose, by a test against the exact share of rays.
- Images without an emitter are as before, to the bit.
- The open items of both are gone from `packages/graphics/TODO.md`, the edge's figures kept in this work's record.

## Stages

1. **Emission once.** `getLit` in `illumination.wgsl.ts` and `illumination/compose.frag.ts`; the clamp at `1 + emissive`
   in `chunks/output.wgsl.ts` and the eight GLSL programs that write the input (cylinders, gaussian-splats, image,
   lines, mesh, points, spheres, text). Tests first, failing today, WebGPU and WebGL. Marks, which the shaded input
   holds, looked at on an emitter.
2. **What it throws**, if the author chooses once: the factor in `illumination.wgsl.ts` and
   `illumination/trace.frag.ts`. The exposure applied to it either way: the ambient light has it, this has not.
3. **Texts**: section 4 of `packages/graphics/_spec/effects.md`; the entry in `.changelogs/unreleased/`, for 5.x too
   (v5.14.0 counts both twice); the occlusion item out of the TODO, with a sentence in the spec's section 3 on why the
   edge's direction stays.

Both trace and compose are drawn on both backends before a commit, the browser cases with illumination run, and the
frame timed on both: a multiplication a pixel, so no difference is expected.

## Questions for Gate 0

Answered by the author with "Emitter once": yes to the first, doubled as today for the second, yes to the third.

1. **Count the emitter's own light once?** Recommended: yes. Scenes tuned to today's look get dimmer emitters: 208 to
   168 in red for a lone sphere at emissive 0.25.
2. **What it throws on others: doubled, or once?** Doubled keeps today's glow around it; once is close to exact light.
   To be judged by the pictures.
3. **Drop the occlusion item?** Recommended: yes, for want of a gain.

## Risks, and out of scope

- MolViewSpec stories and the mesoscale explorer set emission: those with illumination on change.
- The WebGL side was read, not drawn, before Gate 0. Built, it had a defect of its own ([state.md](state.md)).
- Out of scope: a guard band on the canvas ("guard band is too expensive for realtime"); emission in glow light, which
  is not drawn with illumination.
