# Lane SETTINGS: the Settings view, its Behaviors, a searchable canvas card

**Model**: strong. **Owner**: LOOKS' agent, resumed while warm right after EXPORT (LOOKS-2 follows on you). **Base**:
`struct-viewer` (`git reset --hard struct-viewer` first, then `git log --oneline -1` shows the head commit your launch
names, or a later one; stop otherwise). Branch `struct/settings`. Beside you: SELECTION-2 in its fix round (the
Selection panel, `printPartName` in the plugin's selection).

**Why**: the slice's SETTINGS row (the Settings foot tab is a stand-in, "Settings."), plus the author, 2026-11-26:
"add the focus behavior toggle to the settings panel too"; "the canvas settings sucks (no search, headers for sections
that only have 1 element)". [fixes.md](../fixes.md); [loop.md](../loop.md) › v5's fidelity, Layout is checked.

**Read first**: `.scaffolds/struct/design/views.md` › Settings (optional) and Canvas settings (grouped forms per
`settings.set` area: Appearance, Camera, Interaction, Performance, Viewer, Advanced; Behaviors from
`models.behaviors` with label, description, switch, folded params, what it runs on, Reset, a failed one's reason;
extensions' sections; the Storage view with `storage.*`; device settings marked "This device"; EC-42), persistence.md;
the plugin's `settings`, `behavior.list`/`params`/`set-enabled`/`update` (FOCUS made them generic: category, params from
the engine), `storage.*`; your canvas card (`views/looks/canvas-card.tsx`) and `FormGroup`; v5's settings
(`packages/plugin/ui/src/` the settings and the plugin config it exposes) for fidelity; `Mocks/Settings` (to retire).

**Items**, a commit at each, a test each that fails on the parent:

1. **The Settings view** replacing the stand-in: the grouped forms by area, extensions' sections, the Storage view (or
   "This viewer keeps nothing between visits" without a store), Forget and Forget everything (it alone asks, inline,
   once); every v5 setting a person had reachable (a table, run not tabled). Proof: Node model and jsdom view tests.
2. **Behaviors**: every optional behavior from `behavior.list` grouped by category, the focus surroundings first; its
   switch, its params' form folded (`behavior.params`, lazy), what it runs on, Reset, a failed one's reason and its
   switch to try again; through the generic commands only (nothing focus-specific). Proof: tests (list, toggle, params
   edit one step, a failed behavior).
3. **Search, in both**: the Settings view and the canvas settings card take a search field that filters rows by label
   and description, opening the sections that match, as a shared `@molstar/ui` pattern for long forms (a params form's
   search); no heading over a section of one row (the row stands alone, or joins its neighbour), as a rule in
   visual-language and ui's styles spec, applied by the forms. Proof: jsdom tests; `pnpm check:layout`.
4. **Mock retired**: `Mocks/Settings` deleted; `Viewer/Settings` stories (both, an extension section, storage empty
   and full, a search). **Specs**: the viewer's `_spec` › Settings; views.md amended where it changed. Proof: the
   Storybook's type check, the sections.

**How**: headless first; commands for every action; `FormGroup`, `PinnedHeader`, the layout rules; lazy chunks, nothing
new in the minimal spec (the row is +141.4 of +145 kB); code and specs cite spec sections, never `.scaffolds` design
files.

**Where**: a worktree on `struct/settings`. Touches the viewer's settings view (new `views/settings/`), the canvas card,
ui's params form (search) and styles, the plugin's `settings`/`behavior`/`storage` for a missing argument, their tests
and specs, `Mocks/Settings` and stories. Headers, hot files, stash, network, pane: as every brief (never staged: the
lockfile, manifests, configs, the work folder, `.v6/`, `packages/struct/TODO.md`; never `git stash`; no network; no
browser pane; leave nothing running).

**Checks**: as EXPORT's brief (`briefs/export.md` › Checks), `pnpm check:layout` alone at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system.

**Report** (under 450 words): commits; each item with its proof; the v5 table; checks; the changelog text; what to look
at in the pane (Settings: search "fog", the focus surroundings' switch and params, Forget everything; Canvas settings:
search "outline").
