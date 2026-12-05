# Lane DOCS: Struct* › Viewer › Docs

**Model**: strong (writing the product's docs from its specs: what to say, for whom, in what order). **Base**:
`struct-viewer` after V5-GAPS' merge, at the launch's commit (`git log --oneline -1` shows it, or later; stop
otherwise). Branch `struct/docs`. Runs alone.

**Why**: slice-6's plan, stage 4 (`plan.md` › Stage 4); the author, 2026-12-01: "we should also write struct* > viewer
> docs in storybook to go over the principles, features etc; similar to how seq* (next) does it at the end of this
slice (maybe stage 4? )"; "start DOCS after V5-GAPS merges". After stages 1–3, so it describes what slice-6 built.

**Read first**: Seq* (next)'s docs as the pattern: `packages/seq/storybook/src/_stories/docs/` (the eight `.mdx`
pages, `live.ts` / `live.stories.ts`, and `_test/docs.test.ts`, which checks them), and how `storybook/packages.ts`
groups them; `packages/struct/storybook/src/_stories/` (Struct*'s stories: design, patterns, viewer); the specs the pages
come from: `packages/struct/plugin/_spec/README.md`, `packages/struct/viewer/_spec/README.md`, the extensions'
`_spec/README.md`, `.scaffolds/struct/design/` (`features.md`, `extensions.md`, `composition.md`, the UX principles),
`.scaffolds/principles/`; `packages/struct/AGENTS.md`. Note that `.scaffolds/` is agent context never cited by code:
the pages say things in their own words and cite the packages' specs, not the scaffold.

**Pages** (`Struct*` › Viewer › Docs, numbered as Seq*'s), a commit each:

1. **Introduction**: what Struct* is (the plugin, the viewer, the app), its packages, its three readers (people,
   agents, other apps), where to go next.
2. **Principles**: the principles the product follows, as it follows them (commands as the one way in, one step per
   gesture and undo, headless models with optional views, lazy extensions, v5 fidelity), each with the place it shows.
3. **Features**: what is built, by area (Home, Scene, Selection, the sequence band, Snapshots and Story, Animation,
   Export, the consoles, Settings, the extensions), each linked to its view's stories.
4. **Concepts**: the plugin and its features, commands and their results, transactions and the history, the scene and
   its nodes (with v5's properties nodes), selection and focus, looks and themes, sessions.
5. **Extending**: the extension host, its places, lazy parts and their stubs, a minimal extension end to end (a live
   example if a story can carry it).
6. **Embedding**: the hosts: `createStructViewerHost`, `<struct-viewer>`, the URL parameters (link the viewer spec's
   table), host settings overrides, disposal.
7. **Performance**: the budgets and how they're measured (sizes, the quick lane, allocation guards), what is lazy.

For each: written from the specs, never copied (a page cites its spec section by path and heading); live examples where
a story already shows the thing (as Seq*'s `live.ts`); the pages tested as Seq*'s are (`docs.test.ts`'s checks: every
link resolves, every cited section exists, every live example mounts) in Struct*'s storybook package; registered in
`storybook/packages.ts` under Struct*'s group.

**How**: the look in Storybook: `pnpm -C storybook storybook` is likely running already on the machine (the author's);
if not, build or run it in your worktree on another port through the preview tools, never kill another process. Open
every page, follow every link and live example, light and dark; say what each showed.

**Where**: a worktree at `.claude/worktrees/docs` (made by the orchestrator). Touches `packages/struct/storybook`
(a `docs/` folder under its `_stories`), `storybook/packages.ts` if the group needs it, specs only to fix an untrue line
found while writing (say so). Not: source code. Manifests, configs, the lockfile are hot: change them only if needed,
never stage them; list them. Headers per `AGENTS.md` (`.mdx` as Seq*'s pages have them). Never `git stash`. Write only
in your worktree and your own temporary space. Never touch the network.

**Checks**: `node .scaffolds/struct/execution/merge-checks.mjs --base struct-viewer` (storybook tsc, lint, format, the
docs test). Every test run with `--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`,
each its own argument.

**Commit as you go** (`struct(docs): …`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`). **Stop
when** the pages are written and the checks are green, or a step is refused by the permission system (report it; don't
work around it).

**Report** (under 600 words): commits; each page with what it covers, its cited sections and live examples; untrue
spec lines found and fixed; each check with its exit code; the changelog text (for `.v6/changelogs/struct-docs.md`);
what to look at.
