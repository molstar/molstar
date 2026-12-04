# Lane HOME: Home, its load actions and drop

**Model**: fast (a view ported from its mock onto built commands and models). **Base**: `struct-viewer` (`git reset
--hard struct-viewer` first, then `git log --oneline -1` shows the head commit your launch names, or a later one; stop
otherwise). Branch `struct/home`. Beside you: the lanes the launch names (disjoint files).

**Why**: slice-2, stage A, wave 2 ([plan](../plan.md); the slicing plan's HOME row,
[slicing.md](../../foundations/slicing.md) › slice-2: Home with its load actions and drop, the remote states well; the
`@molstar/ui` row it owns: the per-element drop target). Rows F-HOME-1…3, F-LOAD-1…9, F-LOAD-12. Mock retired:
`Mocks/Home`.

**Read first**: `.scaffolds/struct/design/` views.md › Home (optional) and its Defaults; formats.md (loads, drop: the
overlay allocates nothing per drag-over, ten files one step); ux-principles.md (Core tasks: opening an entry is two
steps; Undo, no confirm); visual-language.md B9; edge-cases.md EC-51, EC-52; features.md F-HOME-\*, F-LOAD-\*; the mock
`packages/struct/storybook/src/_stories/mocks/Home/`; the viewer as SHELL built it (`packages/struct/viewer/`, its
`_spec/README.md`: how a view is a tab, a spec section, a model); the plugin's names sheet
(`packages/struct/plugin/_spec/README.md` › Names: `models.loadActions`, `models.session`, the `data.load-*` commands);
the params form (`@molstar/ui` `components/params/`, FORMS's rows: the editor registry, disabled with a reason).

**Items**, a commit at each:

1. **Home's model** (headless): the session line while something is loaded ("1CBS · 3,624 atoms"; none when empty),
   Clear only while loaded, the wells from `models.loadActions` and the extensions' import entries (not a fixed set;
   MolViewSpec and SeqViewSpec as formats, not wells), the first open, a load in flight busy, an entry already loaded
   offered as Load a copy. Proof: `_test/home-model.test.ts` in Node.
2. **Home's view**: the wells with their titles and muted descriptions, each well's form through `ParamsForm` (its
   own groups, never a bold sub-fold), the footer "Search every command ⌘K", the entry field focused on an empty
   viewer, narrow as a sheet. A failed load goes to the status line with its hint and Retry, the well keeps its height;
   a check on what is typed stays at the field. Proof: jsdom tests per row (F-HOME-1…3, EC-51, EC-52 in titles).
3. **A load from Home opens Scene** while Home is open (F-HOME-3); Home at start when empty (F-HOME-2, the app's
   choice). Proof: tests.
4. **Drop**: a per-element drop target in `@molstar/ui` (the row it owns), Home's Open files a drop target, the
   overlay allocating nothing per drag-over; ten files dropped load as one step. Proof: tests; an allocation case for
   drag-over.
5. **The mock retired**: `Mocks/Home` deleted; a Storybook story of the built Home over the real plugin in its place
   (or say why not). Proof: the Storybook's type check.
6. **Spec**: the viewer's `_spec/README.md` › Home. Proof: the section.

**How**:
- **headless first**: Home's state in a DOM-free model, the view optional over it.
- **a command Home needs that the plugin lacks** is Home's own (designed in commands.md where its design is, probes in
  the plugin's `src/_test/api-types.ts`), or a stop if it changes the plugin's shape.
- **minimal code**: compose `@molstar/ui` and the viewer's parts; a file past 800 lines is a question, past 1500 a
  failure.
- **lazy parts awaited** in tests before the gesture they check.

**Where**: a worktree on `struct/home`. Touches `packages/struct/viewer/src/views/home/` (or where SHELL's layout puts
views), the viewer's spec section, `packages/ui/src/` for the drop target only, `Mocks/Home`'s deletion and its
replacement story. Out of scope: the shell and stage (SHELL's), the plugin but a Home command. Headers: the repository's
rule (`@author` of the git user, year range to 2026). Hot files never staged: the lockfile, manifests, configs, the work
folder, `.v6/`, `packages/struct/TODO.md`. Never `git stash`. Write only in your worktree and your own temporary space.
Never touch the network. Don't use the browser pane: the orchestrator looks.

**Checks**, each its own command from your worktree's root, green only on exit 0 with a non-zero test count; every
test run filtered and always with
`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`:
`pnpm test:unit packages/struct packages/ui apps/struct-viewer <excludes>`; `npx tsc -b`;
`npx tsc -p packages/struct/storybook/tsconfig.json`; `pnpm lint`; `pnpm format:check`; `pnpm check:workspace` (read
past the unbuilt-`lib/` lines); `node packages/ui/_measure/sizes.mjs`; `node packages/struct/_measure/sizes.mjs`;
`pnpm -C apps/struct-viewer build`. If `tsc -b` shows errors in files you never touched, run
`npx tsc -b <that package> --force` first (stale build info). Already red at the base: name it, don't fix it.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 500 words): commits; each item with its proof; each check with its exit code and test count;
assertions deleted, skipped or weakened, and every changed expectation with why; drift, gaps and followups; the
changelog text; what the orchestrator should look at in the pane (story ids, the app's gestures).
