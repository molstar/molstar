# Lane BESIDE: a small ring beside the linear section it leads

**Model**: strong (a design's core: the section layout's placement, the rings layout's hit, the window's input).
**Base**: `claude/seq-seventh-slice-282530` at the orchestrator's head (`git checkout -B seq7/beside
claude/seq-seventh-slice-282530` first; `git log --oneline -1` shows the commit that adds this brief or later; stop
otherwise). Nothing beside you.

**Why**: the seventh slice's plan, Stage 1, after FOLD's merge. A host shows a whole genome's ring and the region it
looks at in one short band: a small ring at the band's height, at the start of the linear section that follows its
window (the author, 2026-12-10: "as recommended"). No host's words anywhere: the story's genome is a fake one of 24
blocks.

**Read first**: `.scaffolds/seq/design/layouts.md`, "Follow between a ring and a linear section", "A ring beside the
linear section it leads" (B1–B3), Rings, the interaction matrix's rows "a navigator" and "a beside ring",
Configuration; `.scaffolds/seq/design/ring-extension.md` only if the beside ring meets the genome ring;
`packages/seq/core/_spec/README.md` › Versions (FOLD's `0.12.0` line), Section layouts, Rings layout, Tracks layout,
Window, Navigators; `packages/seq/viewer/_spec/README.md` › Behaviors (the `window` behavior), Input; the code:
`core/src/lang/language.ts` (the section's params; FOLD's `folded` as the latest field),
`core/src/render/tracks.ts` (the stacking, around "a bridge's band above the section"),
`core/src/render/layout/{rings,tracks,types}.ts`, `core/src/render/navigator*.ts` (the window pass),
`viewer/src/behaviors/window.ts`, `viewer/src/input.ts` (at 1,519 lines, over the 1,500 limit already: add nothing
there; put new input code in its own module).

**Items**, a commit at each:

1. **The language** (still `0.12.0`, FOLD's bump): `section.beside?: 'start'` and `height: 'follower'` (a rings
   section's `height` union), their docs; a check that `beside` stands only on a rings section that a linear section
   follows (an issue otherwise, its code named). Proof: `lang.test.ts` cases (valid, on a tracks section, with no
   follower).
2. **B1, B3: the placement** in the tracks layout's stacking: the beside ring laid in its follower's band at its start
   (its left in a left-to-right view), its diameter the follower's height (`height: 'follower'`; a px height as given),
   a 4 px gap, the follower's label column and tracks after it; the stacking skips it; no title or labels unless the
   section sets them (`center`, `labels`). Hit-testing is the rings layout's (`at`, `blockAt`) offset into the band; the
   follower's header, its menu and its hit areas move with its label column. Proof: a core test of the layout's boxes
   (the ring's box at the follower's height, the tracks after it, the label column after the ring) and of a hit on the
   ring's band, EC-113 and EC-114 named; an SVG export of the beside view.
3. **B2: the window's press and drag** on the beside ring: the window drawn as an arc in the accent; a press on the
   ring's band (not only its rim) centres the window there; a drag on the arc pans it, its ends resize it, as the
   `window` behavior does for a ring's rim; the keyboard as the window's. A stacked ring keeps its press (selection):
   a test of each. Proof: behavior tests in jsdom with the browser's event order (pointerdown, pointermove, pointerup,
   click), the follower's viewport moved; the stacked ring's press still selects.
4. **The story** `Features/Ring beside its region` (`storybook/src/_stories/features/ring-beside/`): a fake genome of
   24 blocks, a linear section of three tracks following it, in a 72 px band (the ring 72 px); its headless twin on a
   fake clock composing it as the story does (a press on the ring moves the follower's window). Proof: the twin's test.
5. **Its performance representative**: the tracks layout's quick allocation case gains a 24-block ring beside three
   tracks: a warm frame allocates as a stacked ring's. Proof: the quick case.
6. **Specs**: core › Section layouts › Beside (B1), core › Rings layout › Beside (B3), viewer › Behaviors › The window
   (B2; a subsection under Behaviors named exactly "The window"). Proof: the sections.

**How**:
- **host neutral**: the window and its follower are the viewer's; nothing the host owns is taken;
- **two consumers**: the beside ring tested drawn by the canvas's draw list and by the SVG export, live in one test;
- **minimal code**: reuse the rings layout's placement and the `window` behavior's drags; a file past 800 lines is a
  question in the report, past 1500 a failure (`rings.ts` is 1,380, `tracks.ts` 1,270: a new module for the beside
  placement);
- **size**: the slice's budget is spent (FOLD: headless +2.3, default +5.1, minimal +4.1 kB against +1, +3, +3); keep
  the beside code lazy where a view without a beside section would load it, and say each row's before and after.

**Where**: a worktree on `seq7/beside`. Touches `packages/seq/core/src/{lang,render}/`, `packages/seq/viewer/src/`,
both `_spec/README.md`s, the storybook's `features/ring-beside/`, and `packages/seq/ext-rondo` only if its tests need a
fixture moved. Headers per the root `AGENTS.md` (`@author David Sehnal <david.sehnal@gmail.com>`, the year range to
2026). Hot files never staged: every `package.json`, the lockfile, `.v6/changelogs/`, `packages/seq/TODO.md`,
`storybook/packages.ts`, `packages/seq/_measure/sizes.mjs`, `.scaffolds/`. A change to `packages/ui` or `packages/core`
stops the lane. Never the network; `pnpm install --offline` only. Struct\*'s tests stay green.

**Checks**, each green on exit 0 with a non-zero count: `pnpm install --offline`; `npx tsc -b` (once `--force` at the
start); `pnpm lint`; `pnpm test:unit packages/seq packages/struct`; `pnpm test:medium packages/seq/`;
`node packages/seq/_measure/sizes.mjs`; `node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/seq` (after
`git add packages/seq`: no file of yours past 1500, `input.ts` not grown); `pnpm check:workspace` (if it fails on a
missing built asset, `node scripts/workspace/assets.mjs` first).

**Commit as you go**; never merge, never push. Commit messages end with
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

**Stop when** green, or a check fails twice after a fix, or a permission is refused.

**Report** (under 500 words): commits; each item with its proof; checks with exit codes and counts; the size rows
before and after; changed expectations and why; drift, gaps, followups; the changelog text; what to look at in the
story (the gestures).
