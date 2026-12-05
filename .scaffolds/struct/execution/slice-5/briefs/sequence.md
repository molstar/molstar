# Lane SEQUENCE: the sequence band

**Model**: strong (a view and Seq*'s parts; a design for large assemblies). **Base**: `struct-viewer` at `6349ec97c` or
later (`git log --oneline -1`; stop otherwise). Branch `struct/sequence`. Started early, beside STATE and PATTERNS (the
author, 2026-11-30: "Yes, start SEQUENCE"), because neither touches the band: stay out of their files (below).

**Why**: slice-5's plan, stage 2; Gate 1 (the author, 2026-11-30: the mocks "fine"; "Yes, as recommended"; the band's
scrolling "scroll past a height only").

**Read first**: `feedback.md` › The sequence band (every entry, its shots in `shots/`) and › Categories › The sequence
band; the mock `packages/struct/storybook/src/_stories/design/mocks/SequenceBand.stories.tsx` (its Decides and
Questions: answered as the page recommends, so one block per entity for 10 copies or more, every copy below; the band's
well as text at 8 %); `packages/seq/AGENTS.md` and `packages/seq/viewer/_spec/`; the viewer's
`packages/struct/viewer/src/views/sequence/`; `@molstar/ui`'s Stage › Split › Sequence Overlay story (the seamless join);
`.scaffolds/struct/design/views.md` and `visual-language.md`'s band lines.

**Items**, a commit at each:

1. **The seamless join**: no active-panel border, no seam, as the Sequence Overlay story; the split still resizes.
2. **One-row navigation**: chains and indices in one compact row (Prism's as the precedent, `shots/seq-nav-prism-1jj2.webp`).
3. **The zoom rail always shown** (a rail option in Seq*, on by default in the band) and its hover working.
4. **Seq*'s wells** for the tracks (the band's well as text at 8 %, the mock's).
5. **The hover label** on a residue (bottom right or over the cursor, per the settings, the canvas's label shared).
6. **Large assemblies** as mocked (1RB8: one block per entity at 10 copies or more, the copies said once).
7. **A secondary element's hover in one instance**: the residue hover highlights one instance, the SS element all 60;
   find where the loci widen (the band's loci, the plugin's, or the engine's) and fix it there; if it is the engine's,
   stop and report before changing it.
8. **Text mode**: the text at the tracks' default height, one scrollbar.
9. **Scrolling**: the band scrolls only past a height; the page's wheel passes through otherwise (Seq*'s wheel handling
   an option).

Out of scope: Shift+click extending and the Shift preview (SELECTION's one gesture everywhere: keep the band's click
path a single place SELECTION can hook); the legend's "Marked (primary/secondary)" names (slice-6).

**How**: Seq*'s changes as options with defaults that keep Seq*'s other hosts as they are (its own tests and stories);
**two consumers** for a new option (the band and a Seq* story or test); **minimal code** (ui's tokens; a new token is a
question); **the look in a browser**: the struct viewer (`pnpm -C apps/struct-viewer dev` or the storybook) with 1TQN,
1JJ2 and 1RB8 (the app's own loads only), light and dark, 360 px, RTL; screenshots of each item into your temporary
space; `pnpm check:layout`, full, at your end. Seq*'s perf tier if you touch its draw or hover (`packages/seq` AGENTS.md).

**Where**: a worktree at `.claude/worktrees/sequence` (made by the orchestrator). Touches `packages/seq/*`,
`packages/struct/viewer/src/views/sequence/`, the band's place in the viewer's stage, the SequenceBand mock (updated to
the built band). Not: `packages/ui`'s components and styles, the struct viewer's other views, the plugin's models
(PATTERNS and STATE are there; if an item needs one, say it in the report instead). Headers per `AGENTS.md`
(`@author David Sehnal <david.sehnal@gmail.com>`, years to 2026). Hot files never staged: the lockfile, manifests,
configs, `.v6/`, `.scaffolds/`, `packages/struct/TODO.md`, `packages/seq/TODO.md` (say TODO text in the report). Never
`git stash`. Write only in your worktree and your own temporary space. Never touch the network except the app's own
loads in the look.

**Checks**, each its own command, green only on exit 0 with a non-zero count, every test run with
`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'` (each its own argument):
`pnpm test:unit packages/seq packages/struct apps/struct-viewer`; `pnpm test:medium packages/seq packages/struct`
(alone); `npx tsc -b`; `npx tsc -p packages/struct/storybook/tsconfig.json`; `pnpm lint`; `pnpm format:check`;
`pnpm -C apps/struct-viewer build`; `pnpm check:layout`; `node .scaffolds/_method/_checks/file-size.ts --instance
.scaffolds/struct`. Run them at the base first (B5). Red at the base: `check:workspace` in a fresh worktree (run
`npx tsc -b` first), the video-export file shuffled (seed 4711).

**Commit as you go** (`struct(sequence): …`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`).
**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report it; don't work around it).

**Report** (under 700 words): commits; each item with its proof (a test red on its parent, or the look with its
screenshot paths); item 7's cause; each check with its exit code and count; Seq*'s new options; the changelog text; what
to look at.
