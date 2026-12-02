# Lane MOCKS: the walk's patterns mocked in Storybook

**Model**: strong (design-heavy: the shared patterns every view will take). **Base**: `struct-viewer` at the
orchestrator's head (`git log --oneline -1` shows the slice-5 plan's commit or later; stop otherwise). Branch
`struct/mocks`. TX runs beside you (ui's commands, forms, the plugin: not stories).

**Why**: slice-5's plan, stage 1. The author, 2026-11-30: "start with implementing the transaction pattern … and the
UI mocks where needed. after that we pause and review these two"; on the selection header "yes, mock it in storybook
first"; on the panels "the UI feels like 'all text' and it's not clear which is action". The author approves each mock
at Gate 1 before stage 2 builds it.

**Read first**: `.scaffolds/struct/execution/slice-5/feedback.md` (the entries below, and their screenshots in
`shots/`: read the images); `.scaffolds/struct/design/visual-language.md`, `views.md`, `interaction.md`;
`packages/ui/src/styles/_spec/README.md`; the existing stories in `packages/struct/storybook/src/_stories/design/` and
`packages/ui/src/*/_stories/` (reuse their support and tokens); the precedents the author pointed at:
`@molstar/ui`'s Stage › Split › Sequence Overlay story (the band's seamless join), Download structure's Provider and
Options (the concise expander), Seq\*'s wells (`shots/seq-wells.webp`).

**Items**, a commit at each; each a story group under `Viewer/Design/Mocks/<name>` (Storybook shows it under Struct*), the real `@molstar/ui`
components where they exist, new parts drawn in the story's own folder (no change to `packages/ui/src` outside
`_stories/`), stub models, no plugin:

1. **Actions vs content**: an action is a button (icon, label, hover, pressed, disabled with its reason), content is a
   row; shown in Selection's header (Focus, Clear, Select all, Invert, Expand to, Around; the count once; every row on
   the start edge) and Measure's actions (Distance … Plane, with "needs 3 points" disabled reasons).
2. **The row pattern and the concise expander**: a row with its eye, an options toggle (pressed while open) and ⋯, its
   options unfolded under it (a well or an indent); the concise expander for sub-panels (Measure's "Options for every
   measurement", Clipping's Kept whole, Position and size, Settings) with its child inset; beside today's for compare.
3. **The toast's timer band** (paused on hover and focus, still under reduced motion; Restore and Undo as actions) and
   **the inspector header's reset** (beside the eye, only when a param differs).
4. **Show as merged with Make a component**: Type; Add / Replace / New component (Name filled from the selection's
   short description; Type None allowed); one Apply; the hint that a representation is removed in Scene.
5. **Clipping's Cut**: the shape chosen in Cut when a cut is made, an added cut keeping it; and **the draw gesture**:
   what to press, what the drag does, what shows while drawing (frames of the gesture as story states).
6. **The sequence band**: the seamless join (no active border), one-row navigation (chains and indices), the rail
   always shown, the tracks in wells, a large assembly (1RB8's 60 copies of A: how it reads), the hover label; built
   on Seq\*'s own parts where it can be (`packages/seq`), else drawn.
7. **The command menu's form**: each chip naming its param, the defaults inline (Download structure: source, ID), the
   extras under Options; a result's short description (the Download commands).

**How**:
- **mocks, not wiring**: no change to a view's model or the plugin; a story's state is a stub; the story keeps its
  states: empty, long text, dark, RTL, 360 px wide;
- **one pattern, many views**: each pattern shown in at least two of the views it will serve;
- **the visual language**: tokens and spacing from ui's styles; a new token is a question in the report;
- **the look in a browser**: `pnpm check:layout --filter struct-viewer-design-mocks` (0 findings) and screenshots of each
  story (light and dark) in your temporary space, listed in the report.

**Where**: a worktree at `.claude/worktrees/mocks` (made and installed by the orchestrator). Touches
`packages/struct/storybook/src/_stories/design/mocks/` (new) and, if a ui part needs a story of its own, `_stories/`
folders under `packages/ui/src`; nothing else. Headers per `AGENTS.md` (`@author David Sehnal
<david.sehnal@gmail.com>`, years to 2026). Hot files never staged: the lockfile, manifests, configs, `.v6/`,
`.scaffolds/`. Never `git stash`. Write only in your worktree and your own temporary space. Never touch the network.
For the look, run Storybook from your worktree on a free port of your own and stop it after.

**Checks**, each its own command, green only on exit 0: `npx tsc -p packages/struct/storybook/tsconfig.json`;
`pnpm lint`; `pnpm format:check`; `pnpm check:layout --filter struct-viewer-design-mocks`;
`node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/struct`.

**Commit as you go**: each item committed before the next.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 600 words): commits; each mock's story ids and what it decides; the choices you made that the author
should confirm (one line each); screenshot paths; each check with its exit code.
