# Lane PATTERNS: the approved mocks into `@molstar/ui`'s patterns and every view

**Model**: strong (shared patterns every view uses). **Base**: `struct-viewer` at the orchestrator's head after TX's
merge (`git log --oneline -1` shows that merge or later; stop otherwise). Branch `struct/patterns`. STATE runs beside
you (the views' edits on transactions: forms' wiring, not their look).

**Why**: slice-5's plan, stage 2; Gate 1 (the author, 2026-11-30: the mocks "otherwise i think the mocks are fine";
"Yes, as recommended"). A look bug is one shared pattern, used by every view.

**Read first**: the mocks in `packages/struct/storybook/src/_stories/design/mocks/` (each page's "Decides" and
"Question" lines: the questions are answered as the page recommends) and their notes in `feedback.md` › Design
questions; `feedback.md` › Categories › Shared patterns (your bucket); `packages/ui/src/styles/_spec/README.md`,
`packages/ui/src/dom/_spec/README.md`; `.scaffolds/struct/design/visual-language.md`.

**Items**, a commit at each; each a `@molstar/ui` part or rule, adopted by every view that has the case:

1. **Actions vs content**: an action toolbar (`ViewToolbar` grown or a new part: icon buttons with the verb as
   tooltip and name, labels from 400 px, menu buttons with a chevron, groups; `Button`'s disabled reason, focusable);
   Selection's header (the count once) and Measure's actions on it; every view's text-like actions swept (Color's Clear
   all, Clipping's outside button, Move's handles, the toast's Restore/Undo).
2. **Rows and folds**: the row pattern (eye, options toggle pressed while open, ⋯), its options in a well one spacing
   step in from the row's start (the author: "the margin of the well could be smaller"), RTL mirrored; the concise
   expander (label, chevron after, "N changed") for every sub-panel, its child inset; Measure's options, Clipping's
   Kept whole, Position and size, Settings, every "Options for …".
3. **The toast** (the timer band at its foot, 5 s by default as a setting, held on hover and focus, still under reduced
   motion, errors without a band) and **the inspector header's reset** (before the eye, only when a param differs).
4. **Menus**: the shared menu (anchored inside its panel, items on the start edge, checkable items with their state,
   dividers between groups only, the key hint at the end, closing when its item runs); "mod" resolved in every key hint;
   the Log's filters and the canvas view menu on it (no "View options" header).
5. **Segmented controls with icons** (Color's Kind, Export's Image/Animation), **numbers at a fixed precision** (the
   full value on focus; Move's Position), **Home's descriptions** (the header's tooltip, a short line inside when open).
6. **The docking rule**: every side panel docks in the side slot as Scene does (resizable, one at a time, the rail's
   state true): Story, Canvas settings, any panel opened on top of another; Settings no longer closing the PAE pane.
7. **The multi-select's dialog lazy** (off the app's start; slice-4's carried item).

Each item updates its mock story to the built part (the story stays the pattern's reference).

**How**: **two consumers** for each part (named in its tests); **minimal code** (reuse ui's parts and tokens; a new
token is a question); **the look in a browser** (`pnpm check:layout`, full, at your end; screenshots of each pattern
in two views, light and dark, 360 px, RTL); identities kept (nothing a control edits keys its container: TX's rule).

**Where**: a worktree at `.claude/worktrees/patterns` (made by the orchestrator). Touches `packages/ui`, the struct
viewer's views (their look and structure, not their models' edits: STATE's), the mocks' stories. Headers per
`AGENTS.md` (`@author David Sehnal <david.sehnal@gmail.com>`, years to 2026). Hot files never staged: the lockfile,
manifests, configs, `.v6/`, `.scaffolds/`, `packages/struct/TODO.md`. Never `git stash`. Write only in your worktree
and your own temporary space. Never touch the network.

**Checks**, each its own command, green only on exit 0 with a non-zero count, every test run with
`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'` (each its own argument):
`pnpm test:unit packages/ui packages/struct packages/extensions apps/struct-viewer`; `pnpm test:medium packages/ui
packages/struct` (alone); `npx tsc -b`; `npx tsc -p packages/struct/storybook/tsconfig.json`; `pnpm lint`;
`pnpm format:check`; `pnpm -C packages/ui test:perf`; `pnpm -C apps/struct-viewer build`; `pnpm check:layout`;
`node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/struct`. Red at the base: `check:workspace` in a
fresh worktree (run `npx tsc -b` first), the video-export file shuffled (seed 4711).

**Commit as you go**. **Stop when** the checks are green, or the same check failed twice after a fix, or a step is
refused by the permission system (report it; don't work around it).

**Report** (under 700 words): commits; each item with its proof (tests red on the parent, the layout check, the
screenshots); each check with its exit code and count; the new parts and tokens; the changelog text; what to look at.
