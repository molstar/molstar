# Lane PATTERNS-2: ui's shared patterns

**Model**: strong (ui's shared patterns: every view uses them). **Base**: `struct-viewer` after TESTS' merge (`git log
--oneline -1` shows the base the launch names, or later; stop otherwise). Branch `struct/patterns-2`. SCENE-FORMS runs
beside you (Scene's and the State tree's forms, Unit cell, Assembly symmetry, the adaptive mark): stay out of its files.

**Why**: slice-6's plan, stage 1; slice-5's `review.md` (the author's second review, 2026-12-01).

**Read first**: slice-5's `review.md` › Menus: submenus, Interaction patterns (Linear's UX tricks), The status toast,
Settings, Selection (Measure's icons), Scene (the eye's column, the tree's height and padding), Scene: the
representation's form (the grouped select menu entry only), The command menu: Preset (the icons entry only), The
sequence band (the resize bar's double-click only); each entry's screenshot under `slice-5/shots/` (the main checkout:
`/Users/davinci001/projects/molstar/molstar-v6/.scaffolds/struct/execution/slice-5/shots/`, ignored by git, so not in your
worktree); `packages/ui`'s specs (shell, menus, params, styles); the principles `ui/rules.md` (§settings-as-set,
§late-parts-read-now) and `testing/rules.md` (§tests-replace).

**Items**, a commit at each; each one shared pattern in `@molstar/ui`, used by every view that has the case:

1. **The grouped select menu**: category headers clearly apart from options (small, muted or uppercase, a rule or gap
   between groups, options indented under them); a long list searchable.
2. **Submenu aim**: a submenu stays open while the pointer moves toward it inside the triangle from the pointer to the
   submenu's near corners; it switches only once the pointer stops or leaves it (as Linear does).
3. **The four interaction picks** (the author: "yes, add them with those four picks"): menus and ⋯ open on
   `pointerdown`, and a drag onto an item released runs it; tooltips instant after the first one shown, while the
   pointer stays in the toolbar; ↑/↓ through list rows (Scene, State tree, Snapshots), Enter opens, Space shows or
   hides; right-click on a row opens the same menu as its ⋯.
4. **The toast** (decided: "maybe do this as a border around undo? and make it subtle?"): no bar under the message;
   the countdown a subtle border running around Undo. Its duration shorter ("5s is prolly too much for most actions"):
   about 3 s by default, longer for a long message or a costly step; held while hovered (as now).
5. **Sticky search**: a panel's search or filter field stays at the top while its content scrolls (Settings, Scene,
   the State tree).
6. **A resize bar's double-click** auto-sizes its pane to its content (the sequence panel, the side panel).
7. **One icon-strip size**: Measure's kind icons the size of Clipping's Cut shapes, every icon strip one size.
8. **The eye's column**: a row's eye in the same column whether or not the row has ⋯ (Scene › Extras' rows).
9. **A tree's minimum height and bottom padding**: Scene's tree keeps a minimum height when short (revisits SHELL's "the
   tree hugs its rows": a minimum, then it hugs) and padding below its last row.
10. **Preset's standard icons**: the command menu's Preset items with monochrome glyphs from the icon registry, not the
    colored thumbnails.

**How**: each pattern with **two consumers** in one test; tests per §tests-replace (a pattern's behaviour in its contract
test, no one-bug tests piling up); **the look in the app** (1TQN; light and dark; 1280 and 390 px): use every control
each item names in a fresh tab of the built app (`/Users/davinci001/projects/molstar/molstar-v6/.claude/worktrees/patterns-2/apps/struct-viewer/build/index.html?pdb=1tqn`
through the preview server `struct-viewer-lane` on port 1343; your own tab), and say what each did. Pointer gestures
(aim, drag-release, tooltips) driven with real pointer paths.

**Where**: a worktree at `.claude/worktrees/patterns-2` (made by the orchestrator). Touches `packages/ui` (menus,
select, tooltips, lists, the toast, panels, resize bars, icon strips, rows) and its specs, the struct viewer's views
only where they adopt a pattern, the command menu's Preset icons. Not: Scene's and the State tree's forms, Unit cell,
Assembly symmetry, the selection's mark (SCENE-FORMS). Headers per `AGENTS.md`. Hot files never staged: the lockfile,
manifests, configs, `.v6/`, `.scaffolds/`, `packages/struct/TODO.md` (say design or TODO text in the report). Never
`git stash`. Write only in your worktree and your own temporary space. Never touch the network except the app's own
loads in the look.

**Checks**: `node .scaffolds/struct/execution/merge-checks.mjs --base struct-viewer` (scoped; it prints the quick lane's
time against the budget: keep your packages under it). Every test run with `--exclude '**/*particle*/**' --exclude
'**/*particle*' --exclude 'packages/prism/**'`, each its own argument. Green only on exit 0 with a non-zero count.

**Commit as you go** (`struct(patterns-2): …`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`).
**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report it; don't work around it).

**Report** (under 700 words): commits; each item with its proof (a test red on its parent, or the look: the controls
used and what each did); new public API in `@molstar/ui`; each check with its exit code and count, and the quick lane's
time; the changelog text (for `.v6/changelogs/struct-patterns-2.md`); what to look at.
