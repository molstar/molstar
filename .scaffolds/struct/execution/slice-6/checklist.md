# Checklist: slice-6

<!-- Stage 0: the plan -->

- [x] `plan.md` written (at slice-5's close, 2026-12-01)
- [x] `loop.md` and `checklist.md` written (the author, 2026-12-01: "ok you can write the loop and checklist for slice 6")
- [x] GATE 0: the lanes and stages as listed ("Yes, as listed"); all 12 extensions in ("Yes, all 12") (2026-12-01)

<!-- Stage 1: the tests, alone -->

- [x] **TESTS** (strong, `1965a845b`: the layout check removed, two races fixed; the budget not met (a 28 s floor of
      imports and jsdom), the medium moves dropped by the author; a second pass proposed) every Struct* and Seq* (next) test file classified and acted on; the quick lane's budget measured
      and recorded; the layout check removed; `merge-checks.mjs` printing the quick lane's time; no behaviour
      change

<!-- Stage 1: the review's fixes, two at a time -->

- [x] **PATTERNS-2** (strong, `6b463e25e`) the grouped select menu; submenu aim; menus on press, instant tooltips after the first,
      arrow keys in lists, right-click = ⋯; the toast's border countdown on Undo and its duration; sticky search; a
      resize bar's double-click; one icon-strip size; the eye's column; a tree's minimum height and padding; Preset's
      standard icons
- [x] **SCENE-FORMS** (strong, `0750430db`) the form's Type and Color theme from the catalog; the form rebuilt on a new definition;
      v5's missing representation types; the State tree's first open; its inspector's gap; Unit cell's properties;
      Assembly symmetry as one action; the adaptive mark an option, off by default; B5's rule into ui's and the plugin's
      specs
- [x] **TESTS-2** (strong, `0d02b8c72`; 37–41 s; the budget 40 s for now, the author) (alone, between the pairs) the quick lane's floor by configuration (a shared jsdom, imports cut);
      the viewer's tests read and consolidated; the plugin's slowest if needed; no medium moves; the budget on a quiet
      machine; the `export.test` flake
- [x] **SEQUENCE-2** (strong, `fba2b8151`) the click toggle and additive selection; unobserved residues' grey; the chain names; Compact
      as Text's option; one panel background; the dark wells' contrast
- [x] **PLAYBACK** (strong, `fccb05cc8`; the engine's transition fix A, the author) the camera's snapping transitions; Snapshots' row selection and ⋯; Play's transitions; Story's
      counter popover; the thumbnail placeholder; the state server out of the viewer; Preset's preview off; the
      console's `transparency, 1`; Enter on a tree row picks only
- [x] **TESTS-2's follow-up** (`4de3deab8`) the shared document put back after each DOM file; a file waits for the
      imports it started; four order-dependent tests fixed

<!-- Gate 1 -->

- [x] GATE 1: the author's look (2026-12-01): 8 entries in `review.md`, all fixed by FIX-1; two of FIX-1's own finds
      fixed in its round
- [x] **FIX-1** (strong, SEQUENCE-2's agent, `bcdf63470`) Gate 1's review: Scene's inspector and other rows' fold; the
      band's copies rows, ruler, tracks and hover mark; Export's crop as v5's; follow-up `5dd982ac9` (a Seq* story's
      digest; the merge checks run Seq*'s stories)

<!-- Stage 2: the extensions (all 12: the author, 2026-12-01: "Yes, all 12") -->

- [x] **EXT-DATA** (strong, `fefc827fe`; the experiment and source-format facts, v5's CCD hierarchy) PDBe, RCSB, wwPDB, Zenodo, G3D, backgrounds
- [x] **EXT-ANALYSIS** (strong, `ed6cd8075`; v5's properties nodes back in every load, the author) DNATCO, SB-NCBR,
      ANVIL, model export (already built), kinemage
- [x] **EXT-PAE** (Sonnet, `954982a83`; the red tone open for the author) the PAE items (the secondary tone, the faint diagonal, the legend's names, the glyph); debug
      helpers

<!-- Stage 3: the rest -->

- [x] **HOSTS** (strong, `fba902033`) embedded, the custom element, URL parameters, accessibility; `models.session.summary` with Home
- [x] **V5-GAPS** (Sonnet, `bb714dd9f`) v5's state actions as commands (Add Trajectory, Boxify, Explode, Unwind assembly, the bounding
      box, theme strength); Snapshots' gaps (a thumbnail on Add, play on load); Sequence's gaps; Animation's (Unwind,
      Spin, state interpolation)

- [x] (`858ee26ac`: condition waits, lazy chunks waited on, 120 s timeouts as a hang detector; 8 runs green, shuffled and concurrent) the tests' waits too tight for a busy machine (compose, debug-helpers, home-view, looks, scene-view: timed out
      at load 85, green alone) and two flakes on a quiet machine (`include-words`, debug helpers' viewer test): fixed
      (§ci-enforces)
- [x] a quick lane timing on a quiet machine after V5-GAPS merges: 29–33 s of 40 (load 4–13), two flakes (in the line above)

<!-- Stage 4: the docs -->

- [x] **DOCS** (strong, `c4aa3c070`) `Struct*` › Viewer › Docs in Storybook, as Seq* (next)'s: introduction, principles, features,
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
- [ ] `foundations/references` (7 design reference images, still tracked): kept as design references, or moved to an
      ignored folder like the shots (the author's call)
- [ ] GATE: the author's look at the slice in the app; `review.md` sorted
- [ ] FINALIZE: the wide run (`merge-checks.mjs --full`); the tests pruned (§tests-replace); the unticked items run, cut
      or carried; reconcile; `foldback.md` with the author's decision; the record; `state.md`'s closing line;
      slice-7's plan
