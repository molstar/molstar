# slice-18: each light by its own rays

## Asked

1. "today, the base lighting comes from a normal render, what would it take to do it in the tracer too? plan".
2. With a picture, while the plan was made: "with ignoreLight one can see overly dark lines at some sphere contacts.
   this looks like an artefact to me ut not sure".
3. "Your pick": the dark line, then stage 1 of the plan. Then "Switch on": the lights' shadows by default.
4. "Is 512 enough as a "ground truth"?", of the steps that errors were measured against; then "both, reflected light
   first": correct the reflected light, and build a march that does not skip thin ribbons.
5. With `slice-17`: "run the independent review", "fix all six", "close slice-17 and slice-18".

## Decided

- How much light arrives is traced, by the ambient light's rays and by rays toward each light; what a surface does with
  it stays with the normal render: as recommended ("Your pick"). In `_spec/effects.md`, section 4.
- Not built: lights by rays where rays hit, too (a seventh of the error left, for more than the first surface costs);
  the material in the tracer (the same image, by itself); an environment and reflections. The last gate passed without
  them.
- `shadowEnable` turns it on, no param of its own, and `shadowThickness` is estimated from the image: as recommended.
- On by default: the author, on pictures, told that the trace is over its budget of time.
- Every light is traced, none picked by chance: the orchestrator, on the times of three.
- Hits beside an outline are kept, for 5 to 8% of the trace's time: the author ("fix all six").

## Delivered

Errors are root mean square differences in 0–255 levels of a grey structure on WebGPU, at rest where a row does not say
otherwise, against exact light: paths cast at its spheres and triangles.

| Item | What | Commits | Verified by |
|---|---|---|---|
| The line where atoms meet | a hit near a ray's start counts only if it is one along the plane of the surface read, too | `8c06c7180` | a ligand's contacts: 0.75 of the light, now 0.81, exact 0.82; tests on both backends |
| Coarse meshes | rays leave the flat facet that shows, not the smooth surface of its normal | `8c06c7180` | an atom of 20 triangles: 13.3 levels too dark, now 0.1 |
| Each light by its own rays | the ambient light's part of the shading in the shaded input's alpha; a ray toward each light | `8c06c7180` | spacefill, the whole molecule: 37.3 to 17.1, close up 8.2 to 4.9 |
| Reflected light | a bounced ray starts on the surface it met, not beneath it | `069341bf4` | spacefill 14.6 to 8.9, surface 16.8 to 9.7 |
| Thin things | rays looked at where cells of the depth say that something may be hit (`TraceRanges`) | `069341bf4` | the light on a cartoon: 12.5 levels too bright, now 2.9; turning 14.6, now 8.8 |
| What the review found | images as wide as a device allows; hits beside an outline; the shadows of strong lights | `ade0dc811` | tests on both backends |
| WebGL's trace | its textures read at their one level | `ade0dc811` | in Chrome, WebGL2, at rest: 9.9 to 5.4 ms (spacefill), 4.9 to 2.5 ms (cartoon), the images the same to the bit |

The trace with the shadows of one light, 1920 × 1080, WebGPU, an RTX 4070 Ti: turning 0.81 ms (spacefill) and 0.40
(cartoon), at rest 4.4 and 2.2; without shadows 0.64, 0.31, 3.3 and 1.5; before this work 0.52, 0.25, 4.2 and 1.6.

## Cost

About 5.5 hours of the session at work, waits for the author not counted (read from its log): the plan with its
prototypes, the dark line and stage 1 took 2.5, reflected light and the march 2.9. The independent review and its fixes
are counted in `slice-17`'s record. No lanes.

Outside the scaffold 40 files, 2,062 lines added and 323 deleted, over a third of the added ones tests.

## Learned

- More steps of the same march are no truth: they take the method's own fault along. Exact light showed two errors, one
  too bright and one too dark, that had hidden each other. Now in the clause that `slice-17` added to the instance.
- A prototype's time is a budget only for what the prototype does: its march had neither of the two rules that the built
  one needed, and the trace took 0.89 ms for the 0.70 planned.
- Pictures of a large structure show what figures of a small one do not: dark patches on a cartoon.
- A time read on one backend says nothing of the other: what cost nothing on WebGPU took up to 39% on WebGL, and
  Direct3D's compiler makes every read by derivatives, also in a branch that is not taken. Timing on both is now a
  clause of the instance.
- The fold-back: merged, one clause, and one of `slice-17`'s (the author: "Merge both first").

## Left open

In `packages/graphics/TODO.md`, "Illumination" and "Effects". Reflections would be a work of their own, its design
first. The commits are on the work's branch alone and have not run in CI.
