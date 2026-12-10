# Lane FOLD: a section folded to one line

**Model**: strong (the language and the tracks layout's sections). **Base**: `claude/seq-seventh-slice-282530` at the
orchestrator's head (`git checkout -B seq7/fold claude/seq-seventh-slice-282530` first; `git log --oneline -1` shows
the commit that adds this brief or later; stop otherwise). Beside you: LINK (`packages/seq/viewer/src/link-*`, the
viewer spec's link sections, the storybook's `features/host-link/`): never edit those.

**Why**: the seventh slice's plan, Stage 1. A host with a short band shows each section as one line and opens the one
the person works in (the author, 2026-12-10: "as recommended"). No host's words anywhere: the story's sections are
generic.

**The field's name**: `section.folded?: boolean` (the language already has `section.collapsed`: the pieces the
`section.collapse` command switches to; the clash and its answer are in the design's "A section folded to one line").
Wherever the design or the plan says `section.collapsed` for the fold, read `section.folded`.

**Read first**: `.scaffolds/seq/design/track-groups.md`, Decision 3 to 5 and 10 ("A section folded to one line"),
Defaults, Configuration, In the specs; `packages/seq/core/_spec/README.md` › Versions, Groups of tracks, Section
layouts, Tracks layout, Track headers, Track groups; `packages/seq/viewer/_spec/README.md` › ViewModel (Groups),
Behaviors (Groups), Header menu; the code: `core/src/lang/language.ts` (the section's params; `group-language.ts` for
how `0.11.0` added a field), `core/src/render/{groups,groups-draw,groups-hooks,headers,headers-draw}.ts`,
`core/src/render/layout/{tracks,text}.ts`, `viewer/src/models/{view,view-folds,view-folds-reveal}.ts`,
`viewer/src/{commands,bindings,header-entries}.ts`.

**Items**, a commit at each:

1. **The language at `0.12.0`**: `section.folded` (boolean, its doc), the version constant and every reader's test that
   names the version moved (`core/src/lang/_test/*`, the docs the description generates, the storybook design pages
   that print it); the changelog line named in the report. Proof: `lang.test.ts` (a folded section validates, a
   non-boolean is an issue); `pnpm test:unit packages/seq` green.
2. **F1, F2: the folded line** in the tracks and text layouts: one row of 24 px (`rows.line`, a render config item)
   with the chevron ▸, the section's name, its visible range and its lit item (the selection's or the hover's first
   item, muted) inline at the row's start over the data, then the one-lane summary of its first track (a ranges layer
   `lanes: 'one'`, a values track as a strip), reusing the group's summary machinery; the height fixed while folded (two
   folded sections: 48 px). A rings section ignores it (`seq.render.groups.layout`-style info, once). An export draws
   no chevron. Proof: a core test over the draw list (the header text, the row's height 24, two folded sections 48 px
   tall), EC-103 named.
3. **The fold as session state** in the viewer: the section's fold in the viewport (as groups' folds: kept by history
   steps, `folded` the opening state, reset on its patch); the chevron's press and Enter on the section header open it;
   the section header menu's Fold folds it; a command (`section.fold { section, folded? }`, session). Proof: viewer
   tests in jsdom with the browser's event order (pointerdown, pointerup, click), `activeElement` after Enter; the
   viewer spec's lines.
4. **The story** `Features/Folded sections` (`storybook/src/_stories/features/folded-sections/`): three generic
   sections in a 72 px band, one open; its headless twin on a fake clock composing it as the story does. Proof: the
   twin's test.
5. **Specs**: core › Track groups › A folded section (F1, F2), core › Versions (`0.12.0`), viewer › Behaviors › Groups
   (the fold, its command and bindings). Proof: the sections.

**How**:
- **host neutral**: the fold is session state the viewer keeps; the host owns no part of it;
- **minimal code**: reuse the folded group's summary and header code; a file past 800 lines is a question, past 1500 a
  failure (`text.ts` is 931: add to it by a new module where you can);
- **its performance representative**: `core/src/render/_test/groups.quick.ts` style: a warm frame of a folded section
  allocates nothing (add the case);
- **lazy parts awaited**: the groups module is lazy (`groups-hooks.ts`): a folded section loads it as a group does.

**Where**: a worktree on `seq7/fold`. Touches `packages/seq/core/src/{lang,render}/`, `packages/seq/viewer/src/` (not
`link-*`), both `_spec/README.md`s (not the link sections), the storybook's `features/folded-sections/` and design pages
that print the version. Headers per the root `AGENTS.md` (`@author David Sehnal <david.sehnal@gmail.com>`, the year
range to 2026). Hot files never staged: every `package.json`, the lockfile, `.v6/changelogs/`, `packages/seq/TODO.md`,
`storybook/packages.ts`, `packages/seq/_measure/sizes.mjs`, `.scaffolds/`. A change to `packages/ui` or `packages/core`
stops the lane. Never the network; `pnpm install --offline` only.

**Checks**, each green on exit 0 with a non-zero count: `pnpm install --offline`; `npx tsc -b` (once `--force` at the
start); `pnpm lint`; `pnpm test:unit packages/seq packages/struct`; `pnpm test:medium packages/seq/`;
`node packages/seq/_measure/sizes.mjs` (reading +0.5 kB, headless +1 kB, default and minimal +3 kB at most: say each
row's before and after); `pnpm check:workspace`.

**Commit as you go**; never merge, never push. Commit messages end with
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

**Stop when** green, or a check fails twice after a fix, or a permission is refused.

**Report** (under 500 words): commits; each item with its proof; checks with exit codes and counts; the size rows;
changed expectations and why; drift, gaps, followups; the changelog text; what to look at in the story.
