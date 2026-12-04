# Lane SCENE-OTHER: Scene's other rows, the places on one model

**Model**: strong (a place's contract the next four extensions fill). **Owner**: a fresh agent (PLACES' agent is cold;
rebuild from the PLACES and PLACES-2 rows in slice-2's `findings.md` and the code). **Base**: `struct-viewer`, in the
worktree given at launch (already reset and installed; `git log --oneline -1` shows the head named at launch or
later). Branch `struct/scene-other`. Nothing beside you.

**Why**: slice-3's plan › Stage 1: Assembly symmetry and the PAE fill Scene's other rows, so the place is built first.
And `packages/struct/TODO.md` › Places: the plugin's `PlacesModel` is built and tested but imported by nothing; the
viewer resolves its places itself. Two resolutions of one contract drift; the extensions get one. [loop.md](../loop.md)
› Layout is checked, B9 (proof in the app's composition).

**Read first**:
- extensions.md › The places (the table's **Scene other row** and **Stage pane** rows, the lifecycle and edge-case
  columns), › Two entries, › Lazy loading; composition.md › Parts have ids, Closed places.
- EC-222, EC-40, EC-224 in edge-cases.md.
- The plugin's `src/extensions/places.ts` (`PlacesModel`) and its tests; the plugin `_spec` › Extensions › Places.
- The viewer's place resolution (grep `places` in `packages/struct/viewer/src`), Scene's tree (`views/scene/scene-tree.ts`,
  the `other` group), the inspector's primary action, `viewer.editors`; the viewer `_spec` › Scene, › Places.
- The Storybook's extension stand-in (`packages/struct/storybook/src/_stories/design/code/examples/extensions.ts` and
  the places stories).

**Items**, a commit at each, each test shown failing on the parent:

1. **One places model**: the viewer reads its places from the plugin's `PlacesModel` (registered parts, a lazy part's
   stub places with `when` and label), not its own resolution; the viewer's duplicate removed. Proof: plugin and viewer
   tests over one composition; a lazy extension's stub row shown before its chunk loads.
2. **The Scene other row**: the contract as extensions.md's table (`id`, `when(structure)`, label, a reactive line, an
   optional eye as a command, an optional `opens`, a folded body `View<{ structure }>`), drawn in a structure's Other
   group: eye, label, line, fold, busy while its command or an async `opens` runs; with `opens`, an Open button
   (`panel-right`), Enter or double-click on the row, and the inspector's primary action. Not shown when `when` is
   false (EC-222); asked again when its outside state changes (EC-40); a pending debounced edit cancelled when the
   structure goes or the row folds (EC-224); long labels cut. Proof: jsdom tests per case, one through the app's
   composition (`apps/struct-viewer`'s spec).
3. **The stand-in on it**: the Storybook's extension stand-in gains a Scene other row with a body and an `opens` (a
   stage pane), and a `Viewer/Scene` story shows it (folded, unfolded, busy, Open); the places stories use it. Proof:
   the stories; `pnpm check:layout --filter struct-viewer-scene` and the places stories at 0.
4. **The empty Focus group dropped** (slice-2 `fixes.md`: "Scene keeps an empty Focus group"): after Esc or Clear
   focus, no "Focus · nothing focused". Proof: a test.
5. **Specs**: the plugin's › Extensions › Places, the viewer's › Scene and › Places; extensions.md where it changed.

**How**:
- **host neutral**: the extension owns its row's content; the viewer draws the row's chrome only.
- **two consumers**: the row tested with the stand-in and a second minimal extension, live in one test.
- **minimal code**: reuse Scene's row pattern and `@molstar/ui`'s parts; files under 800 lines.
- **lazy parts awaited**: the viewer's test fixture preloads lazy chunks; a new lazy part is added there.
- Nothing new in the plugin's minimal spec (+145.9 of +147 kB) or the app's start (4,914,127 of 4,930,000, under 1 %
  headroom after this lane's neighbors: trim before adding). Measure both.
- Code and specs cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/scene-other`. Touches the plugin's `extensions/`, the viewer's places and Scene views,
the Storybook's extension stand-in and stories, their tests and specs. Out of scope: real extensions (SYMMETRY,
MODEL-ARCHIVE come next). Headers: `@author David Sehnal <david.sehnal@gmail.com>`, year range to 2026. Hot files never
staged: the lockfile, manifests, configs, the work folder, `.v6/`, `packages/struct/TODO.md`; declare needs in the
report. Never `git stash`. No network. No browser pane. Leave nothing running; wait for background work before ending
your turn.

**Checks**, each its own command, green only on exit 0 with a non-zero test count:
- `pnpm test:unit packages/struct packages/ui apps/struct-viewer --exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`
  three times, one with `--sequence.shuffle.files`; any unhandled error fails it;
- `npx tsc -b`; the Storybook's `tsc`; `pnpm lint`; `pnpm format:check`; `pnpm check:workspace`;
- `node packages/struct/_measure/sizes.mjs`; `pnpm -C apps/struct-viewer build` (its start budget);
- `node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/struct` and `no-design-citations`;
- `pnpm check:layout --filter struct-viewer-scene`, then the places stories (never beside a test run).
`file-size`, the workspace check and lint before you report.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report it; don't work around it).

**Report** (under 300 words): commits; each item with its proof and its parent-red evidence; each check with its exit
code and test count; sizes; the changelog text; what to look at in the app (1TQN: a stand-in row is not in the app, so
say how the orchestrator sees the row in the composed app, or in which story).
