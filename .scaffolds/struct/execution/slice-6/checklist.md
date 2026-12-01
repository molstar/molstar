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

<!-- Gate 1 -->

- [ ] GATE 1: the author looks at the fixed entries in the app (each look item's controls used, B3); new finds into
      `review.md`

<!-- Stage 2: the extensions (all 12: the author, 2026-12-01: "Yes, all 12") -->

- [ ] **EXT-DATA** (strong) PDBe, RCSB, wwPDB, Zenodo, G3D, backgrounds
- [ ] **EXT-ANALYSIS** (strong) DNATCO, SB-NCBR, ANVIL, model export, kinemage
- [ ] **EXT-PAE** (Sonnet) the PAE items (the secondary tone, the faint diagonal, the legend's names, the glyph); debug
      helpers

<!-- Stage 3: the rest -->

- [ ] **HOSTS** (strong) embedded, the custom element, URL parameters, accessibility; `models.session.summary` with Home
- [ ] **V5-GAPS** (Sonnet) v5's state actions as commands (Add Trajectory, Boxify, Explode, Unwind assembly, the bounding
      box, theme strength); Snapshots' gaps (a thumbnail on Add, play on load); Sequence's gaps; Animation's (Unwind,
      Spin, state interpolation)

<!-- Stage 4: the docs -->

- [ ] **DOCS** (strong) `Struct*` › Viewer › Docs in Storybook, as Seq* (next)'s: introduction, principles, features,
      concepts, extending, embedding, performance; from the specs, each page citing its sections (the author,
      2026-12-01: "maybe stage 4?")

<!-- Last: measure, finalize -->

- [ ] **the measurements** at full size with the edge cases' outcome column (carried since slice-4)
- [ ] `foundations/references` (7 design reference images, still tracked): kept as design references, or moved to an
      ignored folder like the shots (the author's call)
- [ ] GATE: the author's look at the slice in the app; `review.md` sorted
- [ ] FINALIZE: the wide run (`merge-checks.mjs --full`); the tests pruned (§tests-replace); the unticked items run, cut
      or carried; reconcile; `foldback.md` with the author's decision; the record; `state.md`'s closing line;
      slice-7's plan
