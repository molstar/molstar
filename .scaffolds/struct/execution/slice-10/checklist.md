# Checklist: slice-10

<!-- Stage 1: what is wrong today; no design needed -->

- [x] **FIXES-SCENE** (normal) SCENE-2 the eye in a density channel's inspector works
- [x] FIXES-SCENE: SCENE-3, 11 a right-click opens what "…" opens, on Extras' and extensions' rows; "…" on an extension's node
- [x] FIXES-SCENE: SCENE-8 the inspector's eye names what it hides
- [x] FIXES-SCENE: SCENE-10 a shape can be removed
- [x] FIXES-SCENE: SCENE-15 no "Density-channel", "Extension", "not loaded yet"
- [x] **FIXES-FOCUS** (normal) INTERACT-7 Escape in the band ends the focus first
- [x] FIXES-FOCUS: INTERACT-12 dead rows: Back with no history, Add with nothing selected, the three set rows with no selection
- [x] FIXES-FOCUS: WALK-3 a failed load says the id and why ("xxxx: not found (404)"), at the form too
- [x] FIXES-FOCUS: WALK-20 no false "changed the document" warning after an undo
- [x] GATE 0: the nine questions and the two drafts, as recommended (the author, 2026-12-24); no mocks

<!-- Stage 2: the rows -->
- [x] **WORDS** (small) the agreed table, everywhere
- [x] **ACTIONS** (core) the test over every kind of row, on today's menus first
- [x] ACTIONS: the viewer's table (`RowActionPart`), extensions' entries on every kind; the header's "…"; the bar (ui's N68)
- [x] ACTIONS: a measurement's value, atoms and color; a group's and a section's inspector
- [x] ACTIONS: a click keeps the pick; the split does not move
- [x] **MARKS** (normal, after ui's ROW-PARTS) every color in the tree opens its picker (ui's N69); own look and warning lead somewhere
- [x] MARKS: a channel edited at its row; Density's inspector without its doubles, its groups named
- [x] **SWITCHES** (normal, after ui's ACTIVITY) a stub's eye and `about`; one press from off to shown: density, unit cell, membrane, symmetry
- [x] SWITCHES: SCENE-9, WALK-22 a shown membrane or symmetry is one row, with its node's whole form; off keeps its look; undo works while it computes
- [x] SWITCHES: every control that sets a value edits a key (the tree's and State tree's eyes, frames, targets, Focus' options); the test over the views
- [x] **WAITING** (normal, after ui's CONTENT) density, export, Selection's Apply, Snapshots, Animation, large files show they work and refuse a second press
- [x] WAITING: the 12 loaders fail with a Retry; Scene says "Loading 1TQN…", not "Nothing loaded"
- [x] WAITING: `audit/async.md`'s table walked again: every start answered at once, on a slow network and a slow machine
- [x] WAITING: Cancel only where it stops the work (membrane, symmetry, computed properties, an image's export)
- [x] WAITING: `volume.set-streaming` holds the lane until the first box is read: a slow density server keeps every other edit waiting; the node at once and the box after, or read beside the lane
- [x] WAITING: a load by id or URL reads beside the lane: one way (`before`), a row "1TQN · loading" with Cancel, landing in the order asked; designed 2026-12-25, built after the sessions' review
- [x] WAITING: ✕ on a load stops it (the author, 1JJ2: it did not), one sign for one load and no raw address in it
- [x] **STATE-TREE** (normal) the section in Scene, its button a part, the pick both ways, Back to the row; kept layouts read
- [ ] GATE 1: 1TQN, 9ZZZ, 4V6X; every row clicked, in light and dark, wide and on a phone

<!-- Stage 3: the pointer -->
- [x] **MENUS** (normal) the canvas's menu by mode and selection; a menu for volumes, shapes, particles and the band; two more places
- [x] MENUS: the mode told, its key, "Select mode" in the bar; a press that changed nothing says so
- [x] **ANIMATION** (normal, after MENUS; the author, 2026-12-24: "the less top level icons we have, the better") its tab goes: Play in Scene's inspector half,
  by a button in Scene's toolbar, lit while something plays; Wiggle in Styles; the old id read as the State tree's is
- [x] **NUMBERS** (normal) the ruler's numbering a setting: the file's (default) or the author's; both in every tooltip that names a residue, where they differ
- [x] **FOCUS** (normal, after Seq\*'s BACK) INTERACT-2 its camera move remembered; a click on nothing or on what is focused ends it, Restore; a double-click focuses once; the residue marked in the band
- [x] FOCUS: the sequence's zoom goes with it (the author, 2026-12-25): however a focus ends, the camera and the band both return, by one gesture; a click on nothing in the band too; tried in Chrome
- [x] **SEQ-TRACKS** (normal, after Seq\*'s VALUES and LENS-BAND) `SequenceTrackProvider.cell`: a track brings its own words; a lazy part's come with it
- [x] SEQ-TRACKS: Confidence says "92.3, very high", the words and bands of its 3D label, from one function
- [x] SEQ-TRACKS: the per-residue data of the other extensions, each a track or a reason why not (the plan's table)
- [x] SEQ-TRACKS: each track tried in the app: the band, the lens, a pin, the hover label, the 3D label agree (a mounted
      test an extension, `apps/struct-viewer`; the band has the hover label in place of Seq\*'s card, whose row is tested
      in Seq\*; the membrane has no line in the label)
- [x] SEQ-TRACKS: every track, the built-in secondary structure too, follows the model, the frame and the assembly; what
      was changed in the band stays with its structure (tried on 2N9L's models with PDBe's and RCSB's tracks, 1C3W's
      trimer with the membrane)
- [x] SEQ-TRACKS: Retry in the viewer beside the band's message for a track left out (the issue's `action` has it, the
      Log shows it), after the embedding lane
- [x] **EYES** (normal, older than the branch) what an eye says is what is drawn: after an assembly or model switch, a preset, in copies, for contents hidden by text: built (2026-12-25), being read
- [x] **LOOKS** (normal) the inspectors of Density, Focus and a representation; the empty start's first step (2026-12-25)
- [x] LOOKS: rows and forms that move under the pointer (WALK-23 to 25); WALK-34 to 38 (the size of a measurement's
      label: for the author)
- [ ] **the novice pass** its five tasks, once
- [ ] the fix lane: its failures; its polish listed for the gate
- [ ] the measurements against the plan's budgets
- [ ] GATE: last
- [ ] FINALIZE
