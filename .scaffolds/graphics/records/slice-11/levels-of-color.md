# slice-11: levels of color

## Asked

- "we need to be able to control visual and color changes with the same metric".
- The cost of caps on cut surfaces, first.
- "We also need to add support for per residue which is like per atom a per group granularity".
- List themes: "Do both kinds but make sure we only pay memory when we use it".
- "for non-particles, lodFade should be 0 and lod tolerance 4"; "Try use gpu for tubes should be on by default".
- "Tubes and mesh cartoon need to have parity. This needs to be in a spec."
- The level spread as a global option; each helix type its color in packs; DNA and RNA traces guessed in the packs.

## Decided

- The metric is the size on screen, Å a pixel; images by the canvas's scale; Å from the camera stays, and is the default
  (the author: "Move the metric"; "Size on screen is ok"). `levels-of-detail.md` §1.
- An orthographic view: layers and colors as the corresponding perspective view, detail by the true size (the author:
  "ortho by size on screen is good").
- Levels by group measured at the atom, by the list at the copy's center; no chain level; the next level where a kind has
  no such part (GATE 0, "Otherwise ok"). `levels-of-detail.md` §10.
- Residue names in packs, not sequence ids ("names enough for now").
- The sides drawn follow each target's own quality (the author). `particle-store.md` §2.
- The store's levels by the target's bounding sphere, as off it (the author asked it revisited).
- The testbed's action kept through `slice-12` (the author).

## Delivered

| Step | What | Commits | Verified by |
|---|---|---|---|
| CAPS | caps of what the GPU's cull draws; none on the store where nothing is cut | `c3445fa82`, `ede64e82c` | finished frames, close, off the store: 17.9 to 5.1 ms (`yeast_atoms_3x3x3`); reviews |
| METRIC | layers by size on screen, images and rays by the canvas | `de229dc20` | Dawn and GL; two reviews; the author in the viewer |
| GROUP, THEMES, LAYERS | levels by group, by target, by copy; once for all layers | `291722213`, `eea3c1b21`, `22e63a02f` | images against the themes themselves; 0.1 to 0.8 ms a frame; reviews |
| RESIDUE, kinds | names and secondary structure of a pack's sites and traces | `a55db2e5b`, `98bb7840b`, `62bdeb519`, `f0b81ac5a` | a test against the structure's colors, residue by residue |
| Cartoons | tubes and levels by default; tube and mesh alike; tight turns, flat ribbons | `29fefb086`, `f67c47e57`, `bca243155`, `a755c2384` | images of both, each option; the HIV capsid timed; reviews |
| Bounds, sides, spread | one sphere for all levels and paths; sides by target; the spread a setting | `1be0f89e3`, `6c99e5bb8`, `9f351c27e`, `e6802d25c` | images on and off the store: 3.2 to 0.12 % of pixels apart |
| Safari | no draws replayed from render bundles there | `7ab21ebe8` | the author's phone |
| The last gate | every lane, every WebGPU file, the full visual suite on seven profiles; two bugs fixed after, their files and cases run again | `83f63477e`, `fdd198a40`, `a6606d5c7` | what still fails is not this work's |

## Learned

- A default changed far from its tests broke what only the full visual suite draws. Now a clause of the instance.
- One kind of defect came back four times: a copy's value or sphere taken of its object, level or path. Now rules of the
  specs.
- "Inherent" was said of a difference that cost nothing to remove. Now a clause of the instance.
- The fold-back: merged, all four items (the author: "Yes").

## Left open

- `packages/graphics/TODO.md`: levels of color and cartoons, surfaces, tests.
- The full yeast cell on the store could not be timed with levels by the list: the card's memory was full.
- Structures of very many small units, whose coarsest surface is finer now: not timed. An export from the viewer's menu:
  not run.
- The scripts that guessed the packs' traces are not in the repository.
- Nothing is pushed. The next work is `slice-12`, ball & stick targets.

## Self-check

Checked in the fold-back, on the claim that its proposals make the loop truer to what was built. Integrated: three clauses
of the instance's manifest, two rules of the specs. Carried: no check reads the merge key, so that rule rests on its
reader.
