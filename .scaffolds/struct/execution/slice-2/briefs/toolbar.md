# Lane TOOLBAR: Clear focus, Esc, Expand, More's icon, a quiet load

**Model**: strong. **Owner**: a fresh agent (INTERACT's and FOCUS' agents are cold; rebuild from their rows in
`findings.md` and the code). **Base**: `struct-viewer`, in the worktree given at launch (already reset and installed).
Branch `struct/toolbar`. Beside you: the lane named at launch.

**Why**: the author, 2026-11-27: "should we add 'clear focus' to the toolbar. currently it's very hard to figure how
how to remove the focus visuals when you click on something"; "also make esc clear the selection too and include the
expand viewport icon in the main toolbar and better icon than ... on the canvas toolbar?". The orchestrator's walk the
same day: Escape leaves the focus; the panels dim for a second or more while a load runs. [loop.md](../loop.md) ›
Layout is checked.

**Read first**:
- `fixes.md` › Open: "No way to clear the focus from the canvas", "Esc, the toolbar's Expand and its '…'", the walk's
  TOOLBAR lines.
- `interaction.md` (Esc's order: tools, overlays, then …), views.md › the canvas toolbar, the stage and its busy
  overlay; the viewer's `_spec` › Stage › Busy (EXPORT-2: `viewerSpec.busy.showAfterMs`).
- Prism's canvas toolbar (`packages/prism/viewer/src/`) for Clear focus's icon and tooltip.
- The plugin's `focus.*` and `selection.clear`, the viewer's canvas toolbar, its key bindings, and the status bridge.
- ui's icon set (registered icons only).

**Items**, a commit at each, a test each that fails on the parent:

1. **Clear focus**: a toolbar button shown only while something is focused (Prism's icon, "Clear focus" with its key
   in the tooltip), running `focus.clear`. Proof: jsdom tests (shown, hidden, runs).
2. **Esc**: after tools and overlays in Esc's order, Esc clears the focus, then the selection (decide: both at once, or
   focus first and the selection on a second Esc; say why in the spec). Never while typing in a field. Proof: tests
   for each step of the order.
3. **Expand on the toolbar**: the viewport's Expand a button on the toolbar, not only under More; More keeps what is
   left. Proof: tests; the layout check at narrow width (what folds under More).
4. **More's icon**: one that says what it holds (view options: Spin, Measure, Canvas settings, Export), from the
   registered set, with its tooltip. Proof: a test of the label; the layout check.
5. **A quiet load**: the panels don't dim while a load runs unless it is a person's blocking task past
   `viewerSpec.busy.showAfterMs` (EXPORT-2's rule); a load's progress shows where reporting puts it (the task pill),
   never a dim over the panels. Find what dims them and fix it at its cause. Proof: fake-timer tests (a 300 ms load:
   no dim; a 3 s load: the overlay after the delay, with Cancel).
6. **Specs**: the viewer's `_spec` › Canvas toolbar, Keys, Stage › Busy; views.md and interaction.md where they
   changed.

**How**:
- Headless first; commands for every action.
- The layout rules; `pnpm check:layout --filter struct-viewer-viewer` and the canvas stories, never beside a test run.
- Nothing new in the plugin's minimal spec (+145.1 of +147 kB: measure) or the app's start budget (4,914,000, about
  4,884,000 now: measure).
- Code and specs cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/toolbar`. Touches the viewer's canvas toolbar, key bindings and stage (the busy
overlay, the panels' dim), the plugin's focus commands for a missing argument, their tests, specs and stories. Not the
preset menu (LOOKS-3, beside you).

**Rules**:
- Headers: `@author David Sehnal <david.sehnal@gmail.com>`, year range to 2026.
- Hot files never staged: the lockfile, manifests, configs, the work folder, `.v6/`, `packages/struct/TODO.md`.
- Never `git stash`. No network. No browser pane. Leave nothing running; wait for any background work before ending
  your turn.

**Checks**: as EXPORT's brief (`briefs/export.md` › Checks).

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system.

**Report** (under 300 words): commits; each item with its proof; what dimmed the panels; Esc's order as built; checks;
the changelog text; what to look at in the pane (1TQN in the app: click a residue, Clear focus on the toolbar; click
again, select two residues, Esc, Esc; Expand; More's icon; load 4V6X and watch the panels).
