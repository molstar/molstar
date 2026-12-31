# slice-19: an emitter's light counted once

## Asked

1. "Plan the undecided emission and occlusion issues": the two questions that `slice-17` left undecided.
2. "Emitter once", of three choices: the emitter's own light once and its glow on others as it was; once everywhere;
   nothing.
3. "Close."

## Decided

- An emitter's own light counts once under illumination: the author, as recommended. Scenes tuned to the old look get
  dimmer emitters. In `packages/graphics/_spec/effects.md`, section 4.
- What it throws on others stays doubled, a look: the author. Once would be close to exact light. The same section.
- Ambient occlusion's surface direction at a canvas's edge stays as it is: the author, as recommended, for want of a
  gain. In the spec's section 3.

## Delivered

Red in 0–255 levels, 1cbs, WebGPU, where a row does not say otherwise.

| Item | What | Commits | Verified by |
|---|---|---|---|
| The emitter's own light | in the shaded input alone; the compose adds back what the share of the light left took of it, at the renderer's exposure | `f2fa79eef` | an emitter among atoms that cover it against light cast exactly: 29 levels too bright, now 0.2; a lone sphere of emissive 0.25: 208, now 168 as without illumination; tests on both backends |
| Above white | the shaded input clamped at 1 plus the emission | `f2fa79eef` | a white emitter in linear light: 2, with the old clamp 1; both backends |
| Unlit emitters, WebGL | the emission no longer in the color that the trace takes for the surface's | `f2fa79eef` | the same tests, which found it |
| What is thrown on others | follows the exposure | `f2fa79eef` | 1.46 of what rays find that are cast exactly, at an exposure of 1.4 |

Images without an emitter are the same to the bit (WebGPU, WebGL1); the times are the same. 278 browser cases on each
of WebGL1, WebGL2 and WebGPU.

Occlusion at the edge, the outer 8 pixels against the same ones within a larger frame, 33 cases, in levels: left 4.60,
with the fix 4.92; top 6.23 and 6.38; right 5.77 both; bottom 5.75 and 5.78. An image's guard band helps: 5.4 to 3.5
for atoms, 4.2 to 1.7 for a cartoon.

## Cost

About 0.9 hours of the session at work, waits for the author not counted: the plan with its prototypes 0.4, the work
0.5. No lanes, no review. Outside the scaffold 21 files, 181 lines added and 44 deleted, 126 of the added ones tests.

## Learned

- A fix recommended on one view gave nothing over 33 cases: it was measured again before
  it was built.
- A test that runs on both backends found what reading the second one had missed.
- The fold-back proposed nothing.

## Left open

Nothing of this work. The commit is on the work's branch alone and has not run in CI.
