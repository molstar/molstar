# Lane HIST-LOG-2: the Log with History, its filters simplified; History's and the legends' words

**Model**: strong (a panel's composition and a shared view's filters). **Base**: `struct-viewer` at the orchestrator's
head (`git reset --hard struct-viewer` first, then `git log --oneline -1` shows `9a2771b73` or later; stop otherwise).
Branch `struct/hist-log-2`. CLIPPING-3 runs beside you (Clipping, Selection's representation pickers: not History).

**Why**: slice-4's plan, stage 3 (the fix slice, its queue frozen: the author, 2026-11-29, "Yes, as recommended"). The
author on the Log: "the log we should show together with history i think"; "we should simplify the log categories.
maybe few icons for the most important stuff, rest a popover with extra options" (Prism's History: Steps above, the Log
below in one panel). HIST-LOG made the Log a card of its own with nine filter icons. And the orchestrator's look
(`Viewer/History/After work`): a color step reads "Color by all" (the target where the theme should be: "Color all by
secondary structure"); the Secondary Structure legend shows raw names ("alphaHelix", "threeTenHelix").

**Read first**: slice-2's `briefs/hist-log.md` and `findings.md`'s HIST-LOG row; `.scaffolds/struct/design/views.md`
› History and Log, and `reporting.md` › One log, Language; Prism's History panel (`packages/prism/viewer/src`, read
only, for the composition); ui's `history/`, `log/` and their specs; the shared `ViewPart` and dismissal rule
(UI-FIX, merged); the plugin's `models.history`, `models.log`, the step labels' source, the legends' label source.

**Items**, a commit at each:

1. **The Log with History**: one History panel, Steps above, the Log below (a divider the person can move, its height
   kept), the Log's own card retired (its rail tab or command redirected to the panel; a kept layout naming the old
   card still opens). Proof: jsdom tests (red on the parent); the History stories; layout 0 (LTR and RTL).
2. **The Log's filters**: a few icons for the most important kinds (errors, warnings, and at most two more: choose by
   what reporting.md says a person looks for, say why), the rest in a popover with extra options (the shared
   popover and dismissal rule); counts on the icons; the choice kept. Proof: tests of each filter and the popover (red).
3. **History's words**: a step's label says what was done to what ("Color all by secondary structure", not "Color by
   all"): fix it where step labels are made, for every command that names a target and a theme or style, with a test
   per kind of step (red). Proof: the History story's text; reporting.md › Language.
4. **The legends' words**: a theme's legend shows its own labels or `nameToLabel` ("Alpha helix", "3-10 helix"), never
   raw names, for every categorical legend (find them all). Proof: a test per legend (red); the legend stories.
5. **Specs**: ui's history and log specs, the viewer `_spec` › History; views.md's lines if the composition moved it
   (say the text in the report: `.scaffolds` is mine).

**How**: headless first; v5 fidelity for the log (every v5 log level and its filter reachable); the app's start has
about 3 kB left under 4,910,000 B: measure.

**Where**: a worktree at `.claude/worktrees/hist-log-2` (made and installed by the orchestrator). Touches ui's
history and log, the viewer's History panel and rail, the plugin's step labels and legends; out of scope Clipping and
Selection's pickers (CLIPPING-3). Headers per `AGENTS.md` (`@author David Sehnal <david.sehnal@gmail.com>`, 2026). Hot
files never staged: the lockfile, manifests, configs, `.scaffolds/`, `.v6/`, `packages/struct/TODO.md`. Never
`git stash`. No network.

**Checks**, each its own command, green only on exit 0 with a non-zero count, every test run with
`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`:
`pnpm test:unit packages/ui packages/struct packages/extensions apps/struct-viewer`; `npx tsc -b`;
`npx tsc -p packages/struct/storybook/tsconfig.json`; `pnpm lint`; `pnpm format:check`; `pnpm check:workspace`;
`node packages/ui/_measure/sizes.mjs`; `node packages/struct/_measure/sizes.mjs`; `pnpm -C apps/struct-viewer build`;
`pnpm check:layout --filter struct-viewer-viewer-history` and the legends' stories (never beside a test run);
`node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/struct`.

**Commit as you go**: each item committed before the next.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 500 words): commits; each item with its proof and red run; checks with exit codes; sizes; the
design text for views.md; the changelog text; what to look at (History after a few steps and an error; the Log's
filters; a Secondary Structure legend).
