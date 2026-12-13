# Lane FOLD-2: an open section's header line where a reader can fold it

**Model**: strong (the tracks layout's section header and its input). **Base**: `claude/seq-seventh-slice-282530` at
the orchestrator's head (`git checkout -B seq7/fold-2 claude/seq-seventh-slice-282530` first; `git log --oneline -1`
shows the commit that adds this brief or later; stop otherwise). Nothing beside you in `packages/seq`.

**Why**: the seventh slice's fold-back, decided by the author 2026-12-10 ("As recommended"). The novice pass found that
an open section among folded lines has no name and no chevron: two open sections read "Domains", "Domains", and folding
one back is only the track menu's Fold (`.scaffolds/seq/execution/seventh-slice/fixes.md`, "An open section among folded
lines has no name"). Also in that file: "The header cursor names a section by its id": fold it in (one name).

**Read first**: `.scaffolds/seq/design/track-groups.md` Decision 4 and 10 (an open group's header line: ▾ and its label;
a folded section's line); `packages/seq/core/_spec/README.md` › Track headers, Track groups (A folded section);
`packages/seq/viewer/_spec/README.md` › Behaviors › Groups; the code: `core/src/render/headers.ts`
(`drawsSectionHeader`, `sectionHeaderLine`), `core/src/render/tracks-headers.ts` (`sectionHeaderOf`),
`core/src/render/section-line.ts` (the folded line's name, chevron, hit `section-fold`), `core/src/render/groups.ts`
(an open group's header line), `viewer/src/bindings.ts` (`section-fold` click), `viewer/src/behaviors/header-cursor.ts`,
`viewer/src/behaviors/header-extras.ts` (`headerWords`, the facts' `label`).

**Items**, a commit at each:

1. **The rule**: a tracks or text section a reader can fold (the view holds a folded section, or the section's own
   `folded` is set) draws its section header line whatever `section.header` says (`none` still wins), with ▾ and the
   section's name (the same name the folded line shows) at its start, its states and slots as now. Its chevron is hit as
   `section-fold`, so the existing binding folds it (`section.fold`). Proof: a core test (the line drawn with the name
   and ▾ for an open section beside a folded one; not drawn in a view with no fold and no slot; an export draws no ▾,
   the name kept), shown failing on the parent.
2. **One name**: the header cursor's words and the menu's for a section say the name the line shows, not the id.
   Proof: a viewer test on `headerWords` (or the card) for a folded line and an open header, failing on the parent.
3. **Gestures**: in jsdom with the browser's event order, a click on the open header's ▾ folds the section and a click
   on the folded line's ▸ opens it again; Enter at the open header's cursor opens its menu as before. Proof: viewer tests.
4. **The story** `Features/Folded sections`: its twin asserts Beta's header line names it. **Specs**: core › Track
   groups › A folded section (the open header line), viewer › Behaviors › Groups. Proof: the twin; the sections.

**How**: reuse the folded line's name and chevron drawing and the group header's ▾; no new config item unless asked;
a warm frame of the story allocates nothing (`groups.quick.ts`); a file past 800 lines is a question, past 1500 a
failure.

**Where**: a worktree on `seq7/fold-2`. Touches `packages/seq/core/src/render/`, `packages/seq/viewer/src/`, both
`_spec/README.md`s, the storybook's `features/folded-sections/`. Headers per the root `AGENTS.md`
(`@author David Sehnal <david.sehnal@gmail.com>`, the year range to 2026). Hot files never staged: every `package.json`,
the lockfile, `.v6/changelogs/`, `packages/seq/TODO.md`, `packages/seq/_measure/sizes.mjs`, `.scaffolds/`. A change to
`packages/ui` or `packages/core` stops the lane. Never the network; `pnpm install --offline` only. Never the word
"prism"; nothing names any application that asked.

**Checks**, each green on exit 0 with a non-zero count: `pnpm install --offline`; `npx tsc -b` (once `--force` first);
`pnpm lint`; `pnpm format:check`; `pnpm test:unit packages/seq packages/struct`; `pnpm test:medium packages/seq/`;
`node packages/seq/_measure/sizes.mjs` (each row before and after).

**Commit as you go**; never merge, never push. Commit messages end with
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

**Report** (under 400 words): commits; each item with its proof and its parent failure; checks; size rows; changed
expectations and why; the changelog text; what to look at.
