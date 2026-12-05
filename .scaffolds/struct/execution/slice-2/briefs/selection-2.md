# Lane SELECTION-2: the summary's actions, Measure as Prism's and better

**Model**: strong. **Owner**: SELECTION's agent, resumed after CLIPPING (back to back; MOVE follows). **Base**:
`struct-viewer` (`git reset --hard struct-viewer` first, then `git log --oneline -1` shows the head commit your launch
names, or a later one; stop otherwise). Branch `struct/selection-2`. Beside you: the lane named at launch.

**Why**: the author's looks, 2026-11-26 ([fixes.md](../fixes.md) Open):
- the summary's "…": "the ... here carries quite a lot of weight...." (Previous selection, History, Named selections,
  Save as, Select all, Invert, Subtract from every component, Expand to, Around, all behind one button);
- Measure: "when i add measurement, i should be able to edit it (its properties), not just remove it (under something
  like a ... menu that shows the options for a given measurement)"; "i think the UI could be a lot better. Maybe we
  could click the type of measurement and it directly adds it? prism had that already, we should iterate on that"
  (Prism's: "Points · the latest selections" numbered with residue names and auth ids; each kind a row saying what it
  takes, "points 1–2", "points 1–3", "needs 4 points", "of the selection"; a click adds; "Added" listing each
  measurement with its value). Ours: picks as "1TQN A:54" with "measured" marks, a kind strip, a separate Add, the
  added row only removable.

**Read first**: Prism's Measure and Label section (`packages/prism/viewer/src/features/` its measurement UI and spec
lines) and its points model; your Selection panel and Measure as merged (LAYERS' picks list, QA-LAYOUT's grip and
words, CLIPPING's tool chip and canvas kinds); the plugin's `measurement.*` (`add`, `set-options`, `set-visibility`,
`remove`, `list`) and v5's measurement options (per measurement: label, colors, line, text size; v5's
`StructureMeasurementManager` options); the selection's `history`, `named`.

**Items**, a commit at each, a test each that fails on the parent:

1. **The summary's actions visible**: the common actions (Select all, Invert, Expand to, Around) on the summary as a
   short row; History, Named selections and Save as in their own fold or the summary's menu; Subtract from every
   component where it reads best. The design amended. Proof: jsdom tests; the layout check.
2. **Measure, a click adds**: the points listed as Prism's (numbered, the residue's name with label and auth ids, the
   structure), reorderable (the grip); each kind a row saying what it will take ("points 1–2", "needs 4 points", "of
   the selection") and greyed with that reason when it can't; a click on a kind adds it at once (one undo step); the
   separate Add goes; the canvas tool's entry is no longer a big button in the body (the author: "the 'pick atoms or parts to measure'
   button is really ... out of place there"): a small toggle in the Points header (the tool's icon, its tooltip "Pick
   points on the canvas · Esc stops", pressed while the tool is on), the same tool as the toolbar's More › Measure.
3. **Measurements editable**: the Added list shows each measurement with its points' names and its value (Å, °); a
   row's "…" menu: its options (v5's per-measurement options: label text, colors, line width, text size, visibility,
   the unit), Focus, Remove; edits through `measurement.set-options` (or the command's missing argument added), one
   undo step a gesture. Proof: tests per option.
4. **Specs**: the viewer's `_spec` › Selection (Measure, the summary); views.md. Proof: the sections.

**How**: Prism as the bar and iterate beyond it; headless first; commands for every action; the layout rules
(`pnpm check:layout`); nothing new in the minimal spec; code and specs cite spec sections, never `.scaffolds` design
files.

**Where**: a worktree on `struct/selection-2`. Touches the viewer's `views/selection/`, the plugin's `measurement`
and `selection` for a missing argument, their tests and specs, views.md's lines, `Viewer/Selection` stories. Headers,
hot files, stash, network, pane: as every brief (never staged: the lockfile, manifests, configs, the work folder,
`.v6/`, `packages/struct/TODO.md`; never `git stash`; no network; no browser pane; leave nothing running).

**Checks**: as EXPORT's brief (`briefs/export.md` › Checks), `pnpm check:layout` alone at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system.

**Report** (under 450 words): commits; each item with its proof; the Prism and v5 tables; checks; the changelog text;
what to look at in the pane (pick three residues, click Angle, edit its label and color, the summary's row).
