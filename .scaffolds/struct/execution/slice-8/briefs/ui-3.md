# Lane UI-3: shared row and split patterns

**Model**: strong (shared `@molstar/ui` patterns and every view on them). **Base**: `struct-viewer` (`git reset --hard
struct-viewer` first, then `git log --oneline -1` shows the launch's commit or later; stop otherwise). Branch
`struct/ui-3`. Beside you: V5-3 (plugin features, the Settings form's device params; you don't touch those).

**Why**: slice-8's Gate 1 (the author, 2026-12-01: "ok, let's do a loop for overnight run for this"); `review.md` ›
Sort A4, A5, A7, A8, A9, R10 and the entries they name, with the author's words there.

**Read first**: `.scaffolds/struct/execution/slice-8/review.md` (the entries A4–A9, R10 point to: The author's look ›
Storybook, Home, Scene, Selection; The strong review › Minor `rovingFocus`); `packages/ui/src/dom/_spec/README.md`;
`packages/struct/viewer/_spec/README.md` › Inspector, State tree, Home; `packages/struct/AGENTS.md`; the method's rule:
a look bug becomes one shared `@molstar/ui` pattern used by every view.

**Items**, a commit each; each test shown failing on the parent:

1. **A5, the section row**: Home's built-in load sections and the extensions' sections (Zenodo Import, Tunnels) drawn
   by one `@molstar/ui` row, the chevron at the row's right edge. Proof: a test with both consumers (a built-in and an
   extension's section) asserting the one row; the look.
2. **A7, Scene's fixed split**: the spec changes — viewer › Inspector "The room under the tree … at least 320 px, the
   tree shrinking to scroll first; what it shows never moves the tree" → the tree and the inspector keep one ratio of
   the pane (the tree's part 50 % by default), each scrolling inside its part, so folding or opening rows never moves
   the divider (the author: "i would like to ratio between the tree and inspect to stay the same so it the ui doesn't
   move"). The State tree's split (`ViewSplit`, `keptSplit`) checked against the same rule and on the same pattern.
   Keep "No resizable split" as the spec says unless the shared `ViewSplit` already offers one (then say so). Proof: a
   test that folding Components keeps the divider's offset; the spec lines; the look.
3. **A8, a row's async state**: one `@molstar/ui` pattern: from the press until the work settles, the row shows it
   (a spinner in place of the eye or the icon), its control disabled, `aria-busy`; used by Scene's rows (Extras'
   Density eye, stream density: `scene-other-rows.tsx` `busy(row)` exists, not shown), the extensions' rows and the
   State tree's. The author: "maybe some "async/active" state for the rows?". Proof: a test with two consumers on a
   deferred command; the look on Density.
4. **A9, a list's row actions**: one rule in `@molstar/ui`: a list's rows (Cuts, Measurements, Snapshots, …) show their
   trailing actions always; a dense tree (Scene) keeps them on hover (the author: "should the controls be always
   visible?"). The cut's "Draw it in the scene" icon (`clipping-view.tsx:209`) becomes a labelled switch in the cut's
   Options ("Show the plane") (the author: "the "draw it in the scene" control to be option in the options instead so
   it's more obvious?"). Proof: tests; the look.
5. **A4, docs' code in prose wraps**: Struct*'s Storybook docs pages: inline code (the spec citations on Performance)
   wraps inside the page's width; one docs style for every page. Proof: the layout check on the docs pages at two widths.
6. **R10, `rovingFocus`**: Snapshots' list (`snapshots-view.tsx:103`, hand-written arrows) and particles' list
   (`particle-view.tsx:79`, none; buttons inside the listbox) on ui's `rovingFocus`: one Tab stop, arrows move.
   Proof: keyboard tests.

**How**: two consumers per shared piece in one test; reuse ui's patterns before new ones; files past 800 lines a
question; the look items proven in a real browser (the built app, one tab, closed at your report) and the layout check,
never jsdom alone; Storybook stories for each new pattern.

**Where**: a worktree at `.claude/worktrees/ui-3`. Touches `packages/ui`, `packages/struct/viewer`,
`packages/struct/storybook`, the extensions' `struct-viewer.tsx` only where they render their rows or sections, the
specs they change. Not: `packages/struct/plugin` features (V5-3's), the engine (`packages/graphics`, `model`, `core`:
stop and report). This lane commits its own manifests, references and lint blocks in one commit of their own, listed in
the report. Headers per `AGENTS.md`. Never `git stash`, never a shell `&`. Write only in your worktree and your own
temporary space. Never touch the network except the app's own loads in the look.

**Checks**: `npx tsc -b`, `pnpm lint`, `pnpm format:check`, `pnpm check:workspace`, `node
.scaffolds/struct/execution/merge-checks.mjs --base struct-viewer`; tests with `--exclude '**/*particle*/**' --exclude
'**/*particle*'`; `packages/ui`'s quick lane three times, one `--sequence.shuffle`. One wide run at a time.

**Commit as you go** (`slice-8(ui-3): …`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`). **Stop
when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission system
(report it; don't work around it).

**Report** (under 600 words): commits; each item with its proof and its parent-red test; the spec lines changed (before
and after); the look (what each gesture did, light and dark); each check's exit code and the quick-lane time; any rule
broken.
