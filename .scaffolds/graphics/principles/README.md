# graphics: the principles here

`@molstar/graphics` (`packages/graphics`) is Mol\*'s drawing layer: the canvas, its passes, the GL layer (WebGL and
WebGPU), geometries, renderables and representations. `.scaffolds/graphics/` is its instance of the principles package,
and this README is the manifest the `principles-router` skill reads. It governs `packages/graphics/` (its code, `_spec/`
and tests) and `.scaffolds/graphics/`; the rest of the repository follows its root `AGENTS.md`, which wins
where both speak about the same thing. A change a work here needs in `@molstar/model` is built in that package's scaffold
(`.scaffolds/model/`), and the work here waits for its merge.

**`.scaffolds/graphics/` is a development scaffold**, kept, and never cited by code ([../../AGENTS.md](../../AGENTS.md)).

## Provenance

The package is `.scaffolds/principles/`, shared with the other scaffolds, as it stands on 2026-12-12 (`master` at
`f2754607c`). An update is a re-sync of the shared package, never a fork here.

## Folder map

| The package says | Here |
|---|---|
| `.principles/` | `.scaffolds/principles/` |
| `.design/`, `.sources/`, `.records/` | `.scaffolds/graphics/design/`, `.scaffolds/graphics/sources/`, `.scaffolds/graphics/records/` |
| `.execution/`, `.tmp/` | `.scaffolds/graphics/execution/` (committed and kept, never cited from outside), `.scaffolds/graphics/tmp/` (gitignored) |
| `_spec/` | `packages/graphics/_spec/` (one file an area: `effects.md` stands; the others written by the lanes that build them) |
| skills linked from `.agents/skills/` | not linked: the skill files are read directly ([../AGENTS.md](../AGENTS.md)) |
| the checks: id, path, merge | `node .scaffolds/principles/_checks/<check>.ts --package .scaffolds/principles --instance .scaffolds/graphics` ([../AGENTS.md](../AGENTS.md), Checks) |

## Modules

The router picks from the "Read before" column.

### From the package

| Module | Kind | Read before | Covers |
|---|---|---|---|
| [_core](../../principles/_core/README.md) | rule set | any non-trivial work (the `principles` skill loads it) | how the principles work and how work is run |
| [architecture](../../principles/architecture/README.md) | rule set | the public API (params, events, representation state), performance | API surfaces, performance and its guards |
| [testing](../../principles/testing/README.md) | rule set | tests, guards, drawing tests | test tiers (here the repository's lanes) |

### The project's own

None.

## Adaptations

What is graphics' and in force now. The package's rules hold as written except where a line here says how it applies
them.

- **ui**, **representations**, **queries**: not read by default; the package draws through its own GL layer, holds no
  view models and no query language. A design that adds a param a person sets (a control in an app) reads **ui**'s
  rules on names.
- **Invariant from its hosts** {#graphics-host-invariant}: a need a host measured enters as the package's general
  mechanism, named for what it does, with its own test; no host's name, data, branch or folder in the code, tests,
  specs, designs or this scaffold. Why: the package is every app's, and a host's word in it is one every other app
  reads around. The particle packs measured are test data, not a host's: named in the scaffold's records, each
  described by what it holds in the sources' "Test data" (the author: "A but also describe what they contain").
- **On its own terms**: the designs say what the package is and does; a spec holds a rule and its reason, with no
  history and no host. A figure a host measured stays in the sources and the commit message; the test holds its own.
- **Drawing shown where it must be** (tightens §performance-tested's tiers): what is shown by a pixel or a GPU buffer
  is a WebGPU case on Dawn (skipped without it, required in its CI job; the cases live in
  `packages/engine/headless/src/_test/webgpu-*.test.ts`, the package that holds the `webgpu` peer) or a native GL
  case, the fewest cases; a change to a shader written for both (GLSL and WGSL) is drawn on both before its commit, and
  timed on both where it is timed; before a commit, a param of the canvas or the renderer, new or changed, runs
  `packages/struct` too, and a change to what illumination takes or gives runs `webgpu-hdr-chain`; a new picture case
  runs once on every profile (`scripts/visual-tests.mjs --all --filter <the case>`) before its commit; a drawing test new
  or changed runs once without a GPU too, on a software renderer (`pnpm test:native -- webgpu --software <its file>`), before it is called done; the rest in the
  quick lane; a time is `itWithin` (heavy with its bound). Why: a fresh device compiles its pipelines, a third of a second for
  one, so a drawing case is medium unless one case is its quick representative; a change to a normal passed on WebGL and
  failed on WebGPU; fixes that took no time on WebGPU took up to 39% more on WebGL; Struct\* has a row for every param,
  and three of its tests failed for a new one; emitters ended at white under tone mapping for want of the other; five
  picture cases did not say what they need and failed 74 on a profile that neither the default run nor CI has; CI has no
  GPU, and four faults of tests passed on one every time (a view taken for settled while its pipelines compiled).
- **A leak's test counts what it holds** {#graphics-counted-resources}: a fix of a leak of GPU resources proves it by
  the device's creations minus destructions returning to their baseline over N cycles, on the backend that leaked.
  Why: a pass's resources are released by state another part sets; only the count shows a path that forgets it.
  A test asserting that nothing is held has a graphics context of its own: a shared one holds what other tests left.
- **A frame's time comes from the kept script** {#graphics-frame-times}: `scripts/frame-times.mjs` (finished frames, no
  other loop drawing, one camera, levels settled, runs in turn); a time read otherwise says how, and figures of two
  methods are never compared. A trial build timed has its picture compared with the untouched one's in the same run, at
  one given camera; a run cut off by a time limit counts for nothing, and none is wrapped around a browser's run. Two
  builds compared get an even number of runs (the script swaps their order), the longest frame looked at beside the
  mean, the card before and after; what appears after a jump is timed without waiting for the levels. A difference
  within the spread of one build's runs gets four runs a build, or is written as not told apart. What a frame waits for
  is shown by changing it or by a trace, not by its share of the time. A time read in a browser says whether the
  display's sync was on; under some 25 ms it is read with it off, at most two frames unfinished. Memory is read by
  `scripts/memory-use.mjs`: at rest, at its peak while loading, and after a tour. What a test costs is read without a
  GPU, on CI or a software renderer, never on one: a trim is judged by that. What a view starts (made on demand) or
  keeps a copy is measured in the largest pack too, the card free: the time the page is blocked at each new place, and
  the memory. Why: four other ways of timing each gave a wrong figure that was reported; frame times were right while a
  cell blocked its page for seconds; the second page a browser opens, 5 to 15 % slower, read as a loss, and another
  program's stall as a build three times slower; two runs a build showed a loss that four more did not; 5.5 ms of CPU
  time, reported as a frame's limit and then halved, left it as long; the sync made 17.5 ms of 12.2, and with it off
  alone frames piled up and spoiled the next figure; samples and pixels, next to nothing on a GPU, are much of a test's
  time on CI.
- **An odd figure or a flaky test is explained first** {#graphics-explain-first}: its cause found (one change undone at
  a time, what it shares counted), or it is written down as unexplained; it is called neither noise nor the product's
  fault before that. A test's limit is raised, or a failure set aside, only with its cause named. Why: a real defect was
  taken for the script's fault, and the script's fault for a defect; a failure from run to run was called a one-off
  twice, and a limit one pixel short hid a defect of 1,104.
- **A fix is seen where its defect was seen** {#graphics-fix-seen}: its test fails with the fix undone, and the
  defect's own view (an app, a real frame) is looked at again; a fix without such a proof says so. A visual updated by
  a prop, a theme or a state is compared with the same made at once (bounds, grid, counts, levels), each changed in
  turn, once with units moved by a state. Work cut into turns or commits lists the states left between them, and for
  each what an update, one that fails, a clip, letting go, an image and an export find and do: a test each where that is
  not nothing. A random test draws the area's own special values too: never, always, 0, the
  largest. A change to what is culled, or to the room of its lists, has its first frames after a jump compared, on a
  freshly loaded page, with later ones of the same view. A change to what is compiled when, or to what waits for it, is
  looked at frame by frame with the compiles held back past every limit (a second), and its test holds them back
  (`holdPipelines`) and counts the draws skipped. A change to what is drawn is compared with what it stands for channel
  by channel, in a theme of many colors, never by brightness or the area covered alone. Why: a fix passed its tests and
  changed nothing in the app; "made, not drawn yet", which no other update knew of, was most of what two reviews of work
  cut into turns found;
  three rounds of review each found one more update that left bounds or a grid behind; 1,200 random sets of ranges
  passed while one never drawn left a hole; a page that had shown every view once kept the room that made, and hid
  copies missing from a first frame; a first use was timed to its first frame, and
  that frame was black; two kinds of levels of detail took their color from the wrong values, and figures of the light,
  or of a scene in one color, said nothing.
- **A bound states the figures it stands between** {#graphics-bound-figures}: a test's threshold has beside it the
  figure measured with the change and the one without; a figure of error names its reference, and the reference goes
  through nothing that is judged, nor has a limit of its method (a ray's reach, its steps): where one is kept, the
  figure without it stands beside. Today's picture is no reference. Why: three bounds had their passing figure nowhere
  (one set to 20 measured 1); a later failure then cannot be told from a narrow margin. A reference that was denoised
  hid the denoise's blur, and one traced with more steps of the same march hid two errors, one too bright and one too
  dark. One whose rays ended where the renderer's do showed a gain of 4.7 levels that is 1.0 without, and a thickness
  was judged by its nearness to a picture 16 levels off itself.
- **On and off the page store alike** {#graphics-store-parity}: a change to how particle targets are drawn is made and
  tested on both paths: the same features, comparable cost; a difference is explained and inherent to the method, or a
  defect (the author); inherent only with its cause named and what undoing it would cost. A new kind's test draws two
  unlike targets in one object, one without what the kind needs (a bead, no bonds), and an image case each backend that
  draws it. What two places each decide (a prediction on the CPU and the kernel, the two paths) has one test that
  compares their answers over random input, an object's scale among it. Why: tests of one target on one backend could
  not show another target's colors or sizes taken; compared at last, the two paths had five features' difference and a
  surface drawn wrong; a kernel left out a scale its prediction had, and neither drew the small spheres of a list placed
  smaller.
- **A per-interaction cost is bounded by what changed** {#graphics-cost-by-change}: a hover, a mark, a member made or a
  value written costs what it touches, not the store's size; the lane's test proves it by a doubling of the store (the
  same call count or bytes touched) in the quick lane, and the time under the heavy lane. Why: a large store makes a
  pass over every slot a long task on every pointer move.
- **What is done per copy is looked up before it is written** {#graphics-per-copy-lookup}: before a fix or a feature
  does something for each copy, the spec of the path that does it already (the cull, the page store, the levels) is
  read, and its way taken, or why not is written down. Why: the copies a plane cuts were looked for on the CPU, 93 ms a
  million, which an earlier work had moved to the GPU's cull; the author saw it, no test did.
- **Public API asked first**: a param, an event's field, an exported function or a changed meaning of one is a Gate 0
  question with a recommendation; a v5 API changed is recorded in the migration notes (`.changelogs/`) with the change.
- **Parameters enable; defaults lean finer**: a new behaviour is a parameter whose default is judged by eye on the
  representative data, not a tuned optimum; a default or an Auto value never coarsens quality to save levels, memory
  or time without the author's word. A constant taken from another kind is looked at and timed in the new one. Why: the
  aim is the behaviour shown useful, and the author wants extra quality; a stick's width right for packs doubled a
  structure's frame close up.
- **A lighter loop** (tightens the method's Gates, Stop and ask, and Each step): gates decide direction, not numbers (a
  lane picks and measures its constants against the design's rule); a lane does not stop on a trade-off, it finishes,
  puts the contested part on a side branch with its figures and reports; one review a lane, and one of its fixes where
  they touch what is drawn, for what they broke alone (not of tests or notes): an older fault goes to the package's
  TODO, unfixed, and where the fixes made faults still, the work stops, the area being too complex, and a
  simplification is proposed before anything else; what is written after that and changes what is drawn, or when (a fix
  from the author's look), gets one review before the last gate; questions batched at the gate; short records (a
  findings row a lane, a brief under 400 words). A lane still stops for a copy missing, a public API, a loosened check or a refused step.
  Why: the full loop was slow and detailed at the wrong time; this one ran a whole work with no regression traced to
  it. Fix rounds were left out at first: 8 of some 20 defects a work's reviews found were in the fixes before. Reviewed
  till one found nothing, they went on for 13 rounds, each older fault fixed giving the next its findings; one number
  in place of a dozen answers ended them. A fix from the author's look passed every lane
  with three faults in it.
- **Gates run what their stage reached** (tightens the method's Gates): a gate runs the checks its stage's changes
  reach on the merged tree, widened to the consumers of a changed export; the full set (every package's quick lane,
  the heavy lane, every Dawn file) runs once, at the close, slow suites split into parts run at once, each short of
  CI's limit, but nothing beside a GPU run (a failure under load took a second full run to settle). A step made without a lane runs the file-size check and the budget tests it reaches at its close, as a
  merge would. One that changes a default, of a param or of the visual chosen, runs the visual suite's cases of that
  kind on both backends: two defaults broke what only the last gate's full run saw. Why: the full runs at gates found nothing a scoped run missed, at hours a work.
- **The checks' scope** (`--allow`, `file-size.json`): the folders the works touch (`repr/particles/`,
  `gl/compute/sphere-raster*`, the text shaders and geometry, `canvas3d/` controls, helper, marking, `canvas3d.ts`,
  the passes and shaders of illumination, the passes of ambient occlusion and outlines);
  another folder joins with a work that builds in it. Why: the scaffold is partial.
- **Followups** (§followups) go to the open work folder's `state.md`, then to `packages/graphics/TODO.md` at its close.
- **Headers**: the Mol\* header with the year and `@author` lines; otherwise the root `AGENTS.md` rule.
- **Lane models** (§model-per-task): the strong model for the page store, the sphere raster, marking and shaders and
  their reviews; the fast model for params, events and spec folds.
- **A fold-back at every close** (tightens §reconcile-before-merge): every close writes `foldback.md` with the author's
  decision on its own line. Slices closed before `slice-9` skipped it (the author: "i think we can skip
  foldbacks for this run"): their `foldback.md` records that decision alone, as "not merged". From `slice-9` on, every
  close writes one (the author: "lets do foldbacks from now on").

## Open items

The open work folder's `state.md` (§followups).
