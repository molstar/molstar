# State: slice-3

Started 2026-11-27, after slice-2's close (`records/slice-2/2026-11-27-slice-2.md`). Gate 0 answered ("As
recommended"; video export's defaults configurable).

## In progress

- Stage 2 merged: CMDLANG (`8c9888c7e`), SYMMETRY (`a1aabf98e`). Owners of stage 3: MODEL-ARCHIVE
  (a5570d1e03ca8ea49, `.claude/worktrees/model-archive`), VIDEO (a073e0113e4b10675, `.claude/worktrees/video`).
- Agreed (the author, 2026-11-29: "we can accept these as recommended for now"): the extension API's amendments
  (`commands`, `checkpoint.add`, `stub.prefixes`, scripts in the files dispatcher, `CommandMenuPrefix.changed`),
  recorded in extensions.md › Commands. Still asked: an extension row's body; proposed "inspector always, a compact body
  also under its row".
- Stage 3 merged (2026-11-29, after a cold pickup): VIDEO `6d54f1b36`, MODEL-ARCHIVE `f884b703d`, MODEL-ARCHIVE-2
  (the confidence track drawn) merged after it; budgets: the start 4,940,000, the single file 8,600,000. Checks green
  (3,569 tests, layout 820 pages 0). The looks' leftovers in slice-2's fixes.md › Slice-4.
- Agreed (the author, 2026-11-29, the gate's try: "we should have the two colors"): the box's two tones in 3D, an
  engine change. PAE-BOX (`.claude/worktrees/pae-box`, fresh, strong): the box's pointer fixes, a ✕ on the box (`OverlayButton`),
  the diagonal, the axis labels, the crosshair (`dee8284fe`); the two tones in 3D, one marker bit (`164a47d75`). Agreed (the author,
  2026-11-29: "Yes, keep them"): the box's marks kept in 3D under a hover, both tones their own bits; merged (f98c91946, checks green: 7,846 tests, layout 825 pages 0). PAE-BOX-2 running (the author: the box's ranges on the diagonal and the axes; the tones as look params, "colors should be configurable"); graphics' `backend-neutral` test red on
  struct-viewer (its `.extensions` pattern), the lane narrowing it. EXT-ICONS merged (a6cf22d94; the author: "custom icons per extension if we are going to
  show them on the main canvas toolbar"; `.claude/worktrees/ext-icons`, fresh, Sonnet): an icon is a name or an
  extension's own glyph; PAE's glyph on its toolbar button, pane and row. Still asked: an
  extension row's body (the compact body under its row).
- For SCENE-OTHER-2 (its owner, after a slot frees): the compact body under its row, if agreed; the Storybook
  stand-in's marker transformer has no display name, failing state-tree and origins tests in a shuffled run
  (SYMMETRY's seed 1795820625252).

## Next

- None: slice-4 (`../slice-4/state.md`).

## Verify

Plugin minimal +146.8 of +147 kB; the app's start 4,941,445 of 4,945,000; the single file 8,595,763 of 8,600,000 (slice-4's TRIM first).

Closed 2026-11-29: records/slice-3/2026-11-29-slice-3.md
