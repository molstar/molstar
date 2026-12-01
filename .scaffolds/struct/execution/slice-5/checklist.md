# Checklist: slice-5

<!-- Stage 0: the plan -->

- [x] `feedback.md` sorted into Categories (the author, 2026-11-30: "i think this is everything for now")
- [x] `plan.md` written
- [x] GATE 0: stage 1 started on the author's words ("start with implementing the transaction pattern … and the UI mocks
      where needed")

<!-- Stage 1: the pattern and the mocks -->

- [x] **TX** (`briefs/tx.md`, strong, `b430fc77a`) ui's transactions on `CommandManager`, `endGesture`, the forms'
      phases; the cleared cell's status; the plugin's overlay and the three models; the hidden flag; Density's inspector
      on it; the design into `design/` and the specs
- [x] **MOCKS** (`briefs/mocks.md`, strong, `e884108fd`) actions vs content, Selection's header, Measure's actions, the
      row pattern, the concise expander, the toast's band, the inspector's reset, Show as merged, Clipping's Cut and
      draw gesture, the sequence band, the command menu's form

<!-- Gate 1: the review -->

- [x] GATE 1: the author reviews TX in the app and the mocks; the design questions and §10 answered; stage 2 scheduled
      (the author, 2026-11-30: the mocks "fine"; "Yes, as recommended"; TX "seems to work now, worst case we do one more
      iteration later"; "start the next step")

<!-- Stage 2: the walk's entries (scheduled at Gate 1) -->

- [x] **PATTERNS** (`briefs/patterns.md`, strong, `501fa978f`; docking moved to SHELL) the approved mocks into ui's
      patterns and every view; menus, key hints, segmented controls, docking, precision, the dialog lazy
- [x] **STATE** (`briefs/state.md`, strong, `1eac12630`) the views on transactions (Clipping, Move, Scene, the volume
      representation, the forms, Export's flicker); History's steps; Scene's second click; Hide's toast
- [x] **SELECTION** (`briefs/selection.md`, `b62db2dcb`; item 8: `marking.markInvisible`, configurable) Color, Show as,
      Clipping, Measure, Move, Focus, the Shift gesture everywhere
- [x] **COMMANDS** (`briefs/commands.md`, split from SHELL, `c6a937d87`) the command menu: priority, aliases, Enter, the
      form's chips and Options, the data commands described, Preset's preview, Density streaming's structure field
- [x] **SHELL** (`briefs/shell.md`, `03d38dde9`) docking (from PATTERNS), Settings and the theme, the state tree and
      Animation, Snapshots and Story, the view menu and layouts, Fullscreen, Show controls, Extras and Unit cell, the
      quick Types, Export's session form, the unavailable row rule, Select mode's squeeze
- [x] **SEQUENCE** (`briefs/sequence.md`, `cc25da52b`, `6b01a033d`, started beside PATTERNS and STATE: the author,
      2026-11-30: "Yes, start SEQUENCE") the band's entries

<!-- Last: measure, finalize -->

- [x] **the measurements**: the transaction step, the hover, sizes (at the close; full size with the edge cases carried
      to slice-6)
- [x] GATE: the author looks at the fixed entries in the app (the second review, `review.md`, 2026-12-01: carried whole
      to slice-6)
- [x] FINALIZE: the unticked items run, cut or carried; reconcile; `foldback.md` (started: B1 tests stay fast) with the
      author's decision; the record; `state.md`'s closing line; slice-6's plan
- [x] Screenshots out of git (done 2026-12-01: ignored, purged from the history, the old refs deleted) (the author,
      2026-12-01: "we don't want temp development screenshots to be permanent record for anyone who clones this"):
      `slice-5/shots` (126 files) removed from the history; `foundations/references` (7 design references) still tracked, carried to slice-6;
      `struct-viewer` has no remote yet, so the squash leaves no trace on master; never pushed before they are gone (a
      pushed PR's head ref keeps its commits)
