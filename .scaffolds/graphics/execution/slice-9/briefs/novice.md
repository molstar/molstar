# NOVICE: a scene's levels of detail set and read from the specs alone

**Model**: fast (a stranger to the code, not an expert in it). **Base**: the checkout as it is. A fresh agent, nothing
of the work told to it.

**You are** a developer who draws particles with `@molstar/graphics` in an application of your own. You know
TypeScript, not this library. You report where you were stuck, misled or surprised: that is the result, not the code.

**You may read**: `packages/graphics/_spec/*.md`; `packages/model/_spec/`; the packages' `package.json`; their built
declarations (`packages/*/lib/**/*.d.ts`, `packages/plugin/*/lib/**/*.d.ts`: signatures and doc comments); the
descriptions of params, printed by your script; `apps/docs/src/content/docs/`. **Not**: any `src/` (the two files named
below aside), any `_test/`, `.scaffolds/` (this brief aside), `.v6/`, git history. Where these do not get you on, write that
down as a finding with what you looked for and where; then you may open the one source file that answers it, named in the
finding.

**Tools**: a script as a Vitest file, `packages/plugin/headless/src/_test/webgpu-zz-novice.test.ts` (yours; started for
you: a headless plugin on WebGPU, an image saved), run from the checkout's root with
`timeout 120 pnpm test:native -- webgpu webgpu-zz-novice`. Images are read with your Read tool. One run at a time, each
under two minutes. The GPU draws a frame or two late: a new object's programs compile in the background, so draw until
it settles (`drawSettled` in `level-change.ts`, imported for you).

**Tasks**, in order; for each your expectation from the docs before you run it:

1. **The scene**: a flat sheet of 100,000 particles (a lattice with 8 Å spacing, each a small molecule of 20 points) as
   spheres and, above it, 2,000 copies of 3 compact molecules (some hundred points each, made up) as Gaussian surfaces
   made on the GPU. Levels of detail on.
2. **Read the levels**: at three distances (the whole scene, half way, a few molecules filling the view), which level is
   each kind drawn at, how many copies at each, and which levels are made? By a tint if there is one, and by numbers.
3. **Set them**: (a) coarser everywhere; (b) the molecules as octahedra at twice the distance they are now; (c) a
   dither between levels; (d) no levels at all; (e) the sheet's spheres never smaller than 2 pixels. For each: what you
   expect to see, what you see.
4. **The promise**: the specs say no copy is ever missing. Move the camera from the whole scene to near in 20 steps, read
   the image at each, and say how you would prove it to your users.

**Limits**: no edit outside your script; no network; no search through `node_modules` beyond the packages named; no other
test suite run. About an hour at most; stop at a task you cannot finish and say why.

**Report** (under 900 words): a row a finding, most severe first: what you tried to do, what you read (file and section),
what you expected, what happened, how you got on; its kind (bug, missing helper, missing or wrong doc, confusing name,
look). Then per task: done from the docs alone, done after opening a source file (which), or not done. Then the three
changes that would have saved you the most time. Leave your script in place.
