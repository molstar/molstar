# Checklist: slice-6

<!-- Stage 0: the plan -->

- [x] `plan.md` written (at slice-5's close, 2026-12-01)
- [x] `loop.md` and `checklist.md` written (the author, 2026-12-01: "ok you can write the loop and checklist for slice 6")
- [x] GATE 0: the lanes and stages as listed ("Yes, as listed"); all 12 extensions in ("Yes, all 12") (2026-12-01)

<!-- Stage 1: the tests, alone -->

- [x] **TESTS** (strong, `398407f7b`: the layout check removed, two races fixed; the budget not met (a 28 s floor of
      imports and jsdom), the medium moves dropped by the author; a second pass proposed) every Struct* and Seq* (next) test file classified and acted on; the quick lane's budget measured
      and recorded; the layout check removed; `merge-checks.mjs` printing the quick lane's time; no behaviour
      change

<!-- Stage 1: the review's fixes, two at a time -->

- [x] **PATTERNS-2** (strong, `e94ea4bc6`) the grouped select menu; submenu aim; menus on press, instant tooltips after the first,
      arrow keys in lists, right-click = ⋯; the toast's border countdown on Undo and its duration; sticky search; a
      resize bar's double-click; one icon-strip size; the eye's column; a tree's minimum height and padding; Preset's
      standard icons
- [x] **SCENE-FORMS** (strong, `a73384265`) the form's Type and Color theme from the catalog; the form rebuilt on a new definition;
      v5's missing representation types; the State tree's first open; its inspector's gap; Unit cell's properties;
      Assembly symmetry as one action; the adaptive mark an option, off by default; B5's rule into ui's and the plugin's
      specs
- [x] **TESTS-2** (strong, `c9b588a7d`; 37–41 s; the budget 40 s for now, the author) (alone, between the pairs) the quick lane's floor by configuration (a shared jsdom, imports cut);
      the viewer's tests read and consolidated; the plugin's slowest if needed; no medium moves; the budget on a quiet
      machine; the `export.test` flake
- [x] **SEQUENCE-2** (strong, `274e6e378`) the click toggle and additive selection; unobserved residues' grey; the chain names; Compact
      as Text's option; one panel background; the dark wells' contrast
- [x] **PLAYBACK** (strong, `0afaf1d9f`; the engine's transition fix A, the author) the camera's snapping transitions; Snapshots' row selection and ⋯; Play's transitions; Story's
      counter popover; the thumbnail placeholder; the state server out of the viewer; Preset's preview off; the
      console's `transparency, 1`; Enter on a tree row picks only
- [x] **TESTS-2's follow-up** (`5fabae2f4`) the shared document put back after each DOM file; a file waits for the
      imports it started; four order-dependent tests fixed

<!-- Gate 1 -->

- [x] GATE 1: the author's look (2026-12-01): 8 entries in `review.md`, all fixed by FIX-1; two of FIX-1's own finds
      fixed in its round
- [x] **FIX-1** (strong, SEQUENCE-2's agent, `93f1d42e7`) Gate 1's review: Scene's inspector and other rows' fold; the
      band's copies rows, ruler, tracks and hover mark; Export's crop as v5's; follow-up `42768f1a7` (a Seq* story's
      digest; the merge checks run Seq*'s stories)

<!-- Stage 2: the extensions (all 12: the author, 2026-12-01: "Yes, all 12") -->

- [x] **EXT-DATA** (strong, `973239514`; the experiment and source-format facts, v5's CCD hierarchy) PDBe, RCSB, wwPDB, Zenodo, G3D, backgrounds
- [x] **EXT-ANALYSIS** (strong, `757aab861`; v5's properties nodes back in every load, the author) DNATCO, SB-NCBR,
      ANVIL, model export (already built), kinemage
- [x] **EXT-PAE** (Sonnet, `288e417d0`; the red tone open for the author) the PAE items (the secondary tone, the faint diagonal, the legend's names, the glyph); debug
      helpers

<!-- Stage 3: the rest -->

- [x] **HOSTS** (strong, `e9ab13efd`) embedded, the custom element, URL parameters, accessibility; `models.session.summary` with Home
- [x] **V5-GAPS** (Sonnet, `f5ec848ab`) v5's state actions as commands (Add Trajectory, Boxify, Explode, Unwind assembly, the bounding
      box, theme strength); Snapshots' gaps (a thumbnail on Add, play on load); Sequence's gaps; Animation's (Unwind,
      Spin, state interpolation)

- [x] (`80ea1a616`: condition waits, lazy chunks waited on, 120 s timeouts as a hang detector; 8 runs green, shuffled and concurrent) the tests' waits too tight for a busy machine (compose, debug-helpers, home-view, looks, scene-view: timed out
      at load 85, green alone) and two flakes on a quiet machine (`include-words`, debug helpers' viewer test): fixed
      (§ci-enforces)
- [x] a quick lane timing on a quiet machine after V5-GAPS merges: 29–33 s of 40 (load 4–13), two flakes (in the line above)

<!-- Stage 4: the docs -->

- [x] **DOCS** (strong, `6f9feddde`) `Struct*` › Viewer › Docs in Storybook, as Seq* (next)'s: introduction, principles, features,
      concepts, extending, embedding, performance; from the specs, each page citing its sections (the author,
      2026-12-01: "maybe stage 4?")

<!-- Last: measure, finalize -->

- [x] **the measurements** (`measurements.md`: none breached; near: the minimal bundle 148.5 of 150 kB, Shift hover 99 %,
      a task's progress 94 %, the app's tripwires; raised and re-recorded, the author: "Raise and re-record": the minimal
      bound +175 kB, the perf baselines `--update`) and the edge cases' outcome column (233 tested, 1 named not checked,
      28 untested, 36 not built, 2 dropped)
- [ ] open for the author: ~~the PAE's secondary tone~~ (red kept: the author, "keep the PAE tone red"; the app's default, the engine's
      untouched); ~~a docked PAE pane and Settings together~~ (docked kept: the author, "keep the PAE pane docked, no change"); ~~an exported image's background~~ (the shown one, no engine change: the author); ~~PDB in model export~~ (not now,
      maybe later: the author)
- [x] `foundations/references` (ignored and purged from the branch's history, the author; the records' hashes remapped)
      ~~`foundations/references` (7 design reference images, still tracked): kept as design references, or moved to an
      ignored folder like the shots (the author's call)
- [x] GATE: the author's look moved to slice-8's review (the author: "we can finalize this slice and do the remove, and
      then we do slice 8 with one more review and final fixes")
- [x] FINALIZE (the wide run green: every step, the quick lane 67 s over the wide scope; the edge cases' owners in
      Struct*'s TODO; the fold-back merged; the record; slice-7's plan): the wide run (`merge-checks.mjs --full`); the tests pruned (§tests-replace); the unticked items run, cut
      or carried; reconcile; `foldback.md` with the author's decision; the record; `state.md`'s closing line;
      slice-7's plan
