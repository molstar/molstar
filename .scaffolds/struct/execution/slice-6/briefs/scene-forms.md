# Lane SCENE-FORMS: forms that read the state as it is

**Model**: strong (the plugin's catalogs, lazy registration, the engine's representation types). **Base**:
`struct-viewer` after TESTS' merge (`git log --oneline -1` shows the base the launch names, or later; stop otherwise).
Branch `struct/scene-forms`. PATTERNS-2 runs beside you (ui's shared patterns: menus, the select, the toast, panels,
rows): stay out of its files; use its patterns after it merges, not before.

**Why**: slice-6's plan, stage 1; slice-5's `review.md`; slice-5's fold-back B5, now the principle §late-parts-read-now
(`.scaffolds/principles/ui/rules.md`: "a lazily loaded view or form reads the current value first, then its changes, and
rebuilds on a new definition; a picker lists the catalog, never only what has loaded"), and B4, §settings-as-set ("a
configured value is drawn as set; a runtime adaptation is an option the person turns on").

**Read first**: slice-5's `review.md` › Scene: the representation's form (Type, Color theme, with the orchestrator's
diagnosis), State tree (both entries), Scene (Unit cell's properties), Scene › Extras: Assembly symmetry, The selection's
mark (with the decision); each entry's screenshot under
`/Users/davinci001/projects/molstar/molstar-v6/.scaffolds/struct/execution/slice-5/shots/` (ignored by git, so not in
your worktree); `packages/struct/plugin/_spec/README.md` › Themes, On demand, Scene › Read a node; `features/look/lazy.ts`,
`names.ts`, `engine-themes.ts`, `themes.ts`; `viewer/src/views/scene/scene-inspector.ts`; `selection/mark.ts`;
`views/state-tree/`; v5's Unit cell and Assembly symmetry params (the engine's providers).

**Items**, a commit at each:

1. **The form's Type and Color theme from the catalog**: every representation type and every color theme listed, the
   unloaded ones by name and category, each registered on pick (`ensureLookNames`) before the update; the current one
   always in the list. Size theme likewise.
2. **The inspector's form rebuilt on a new definition** (Molecular surface picked in the strip, missing from Type):
   the form follows the node's definition, not the first inspection's.
3. **v5's missing representation types on demand**: Putty, Backbone, Point, Line, Carbohydrate, Ellipsoid, Label,
   Orientation, Plane, Gaussian volume (whatever v5's registry has that Struct*'s lacks), each a lazy entry.
4. **The State tree's first open**: reproduce first (a fresh app, 1TQN, open State tree: empty; a reload: filled), then
   fix by the rule (the panel reads the tree as it is when it mounts).
5. **The State tree inspector's gap**: the space under the node's header before the Parameters well, as Scene's
   inspector.
6. **Unit cell's v5 properties**: Opacity, Quality, Ref, Attachment and the advanced options, in its inspector.
7. **Assembly symmetry as one action** ("requires 3 clicks, the "fetch" is misplaced and we should just have "show" or
   something, saying it will fetch the data ... to many states for this one"): the eye (or Show) fetches and shows in
   one click, its description saying it will fetch; the Symmetry picker only when there is more than one.
8. **The adaptive mark as an option, off by default** (decided: "maybe make this an option again then?"; "Yes, off by
   default"): a setting beside the marking colors (Settings › Marking); off, the mark is the canvas's `selectColor`,
   `selectEdgeColor` and `highlightColor` exactly as set; on, today's contrast rule. Through the look's props, never
   beside them.
9. **The rules into the specs**: §late-parts-read-now into ui's views spec and plugin › Themes; §settings-as-set into
   plugin › Selection › Marks.

**How**: tests per §tests-replace (each behaviour in its contract test; item 4's test fails on its parent); **the look
in the app** (1TQN; an icosahedral entry for Assembly symmetry, e.g. 1RB8; a crystal entry for Unit cell, e.g. 1CBS):
use every control each item names in a fresh tab of the built app
(`/Users/davinci001/projects/molstar/molstar-v6/.claude/worktrees/scene-forms/apps/struct-viewer/build/index.html?pdb=1tqn`
through the preview server `struct-viewer-lane` on port 1343; your own tab), first open of State tree in a fresh tab,
and say what each did.

**Where**: a worktree at `.claude/worktrees/scene-forms` (made by the orchestrator). Touches the plugin's look and
themes features, scene read-node, the selection's mark, the struct viewer's Scene inspector, State tree, Settings ›
Marking, the extensions' Scene rows (Assembly symmetry, Unit cell), and their specs. Not: `packages/ui`'s shared
patterns (PATTERNS-2). Headers per `AGENTS.md`. Hot files never staged: the lockfile, manifests, configs, `.v6/`,
`.scaffolds/`, `packages/struct/TODO.md` (say design or TODO text in the report). Never `git stash`. Write only in your
worktree and your own temporary space. Never touch the network except the app's own loads in the look.

**Checks**: `node .scaffolds/struct/execution/merge-checks.mjs --base struct-viewer` (scoped; it prints the quick lane's
time against the budget: keep your packages under it); `pnpm -C packages/struct/plugin test:perf` if you touch the
hover path (the mark). Every test run with `--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude
'packages/prism/**'`, each its own argument. Green only on exit 0 with a non-zero count.

**Commit as you go** (`struct(scene-forms): …`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`).
**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report it; don't work around it).

**Report** (under 700 words): commits; each item with its proof (a test red on its parent, or the look: the controls
used and what each did); item 4's cause; new public API; each check with its exit code and count, and the quick lane's
time; the changelog text (for `.v6/changelogs/struct-scene-forms.md`); what to look at.
