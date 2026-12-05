# Lane DOCS-2: words, beta, specs and leftovers

**Model**: Sonnet (closed items across docs, specs and small code cleanups). **Base**: `struct-viewer` (your worktree is
cut at the launch's commit; `git log --oneline -1` shows it or later; stop otherwise). Branch `struct/docs-2`. Beside
you: TESTS-3 (test files, CI, `merge-checks.mjs`; you don't touch those).

**Why**: slice-8's Gate 1 (the author, 2026-12-01: "ok, let's do a loop for overnight run for this"); `review.md` ›
Sort A1, A2, A6, A10, R7, R11, O2, with the author's words there.

**Read first**: `.scaffolds/struct/execution/slice-8/review.md` (the entries these items name: The author's look › Docs
and status, Home's "Download", Code and comments; The strong review › Major (the viewer spec's tabs), Minor (the spec
rows, `.scaffolds` anchors), Polish, The open items, proposed (EC-332/333, EC-327, EC-165/340));
`packages/struct/storybook/src/_stories/docs/`; `packages/struct/*/_spec/README.md`; `AGENTS.md` (code comments cite
specs, never `.scaffolds`; specs terse).

**Items**, a commit each:

1. **A1, "aims to replace"**: `2-principles.mdx:110` "Struct\* replaces Mol\* v5's viewer, so what v5 could do stays
   reachable" → "Struct\* aims to replace Mol\* v5's viewer, …" (the author: "instead of replaces... aims to
   replace"); the same claim anywhere else (docs pages, READMEs, specs, the app's About, `apps/docs`) softened the same
   way. Proof: `rg -i 'replaces (mol\\?\*|the) v5'` before and after.
2. **A2, beta**: Struct\* marked **beta** (the author: "i think we should mark this "beta" for some time until people
   test it. it turned out to be quite a big app"): the first docs page (a note at the top: beta, feedback welcome, v5's
   viewer stays available), the app (a "Beta" badge beside the name in its header and in About/Help, from the viewer's
   spec, not hard-coded in one view: a `viewerSpec` field the app sets), the packages' READMEs
   (`packages/struct/*`, `apps/struct-viewer`), and the changelog entry. Proof: a test that the app shows the badge
   when the spec says so; the look (one tab, closed after).
3. **A6, "Download data"**: the `data.download` action's label (`features/data-loads/index.ts:101`) and Home's form
   titles for it (`home-forms.ts` 248, 269, 344 where they're this action's) → "Download data" (the author: "download
   -> download data?"); the garbled comment above the action fixed; tests that assert the label updated.
4. **A10 and R11, leftovers**: `storybook/packages.ts` 45, 52 comments say what each package is now; the plugin spec's
   Configuration rows' paths as the code's (`selection.measureFrom`, `focus.radius`/`frame`, `data.entries`/
   `minIdLength`, `security.linkCommands`; `interaction.plot.click` was dropped by PLUGIN-FIXES: check), `select.all`
   at `:1682` → `selection.all`, the empty second `## Sequence` removed; code citing `.scaffolds` anchors
   (`§settings-as-set` in `features/canvas/look.ts:69`, `selection/mark.ts:204`; `§ci-enforces` in tests; `biome.json`
   208, 212 naming "packages.md") rewritten to cite a package spec or say the rule; stale spec citations naming no
   section (the review's list) fixed to a real section; the dead exports (`ForTests`, `presets-model.ts` 38 and 219,
   `refOfId`, `PaletteLevelState`, `cutUpdate`, `MoveKindIcons`, `particleFramesKey`, the unused tab ids,
   `stateTree.splitBelowPx`) removed if still unused (grep the repo); `commands/runner.ts:165` the group's finish signal
   aborted on stop; `views/sequence/band-view.ts:106`'s inline layout into the stylesheet. Line numbers are from the
   review: the files moved since; find them.
5. **R7**: the viewer spec's default `tabs` list (`viewer/_spec/README.md:99`) as `viewer/src/spec.ts`'s.
6. **O2, the edge cases' rows**: EC-332/333 retagged in `log.test.ts:47` and the plugin spec (~`:920`) and EC-333's test
   added ("Show issues" shows only the second open's); EC-327's row worded as the code does (the numbering the person
   chose, the other in brackets) and a test on a fixture whose auth and label numbering differ; EC-165 and EC-340 rows'
   Behavior column as the spec's dropped reasons. The rows live in `.scaffolds/struct/design/edge-cases.md`: list the
   new wording per id in your report (the orchestrator commits `.scaffolds/`).

**Where**: a worktree at `.claude/worktrees/docs-2`. Touches docs pages, specs, READMEs, `storybook/packages.ts`,
`biome.json` messages, Struct*'s sources for items 3–4 only, the changelog folder. Not: behaviour beyond the items,
the engine, test files TESTS-3 owns (yours: the tests these items need). This lane commits its own config changes in one
commit of their own. Headers per `AGENTS.md`. Never `git stash`, never `git reset`, never a shell `&`. Write only in your
worktree and your own temporary space. Never touch the network.

**Checks**: `npx tsc -b`, `pnpm lint`, `pnpm format:check`, `pnpm check:workspace`; Struct*'s quick lane and the docs
test (`--exclude '**/*particle*/**' --exclude '**/*particle*'`); `node .scaffolds/struct/execution/merge-checks.mjs
--base struct-viewer` once at the end; a rewrite keeps its identifiers: the `EC-<n>` ids and spec sections cited at the
base and at your head, each one gone named with why.

**Commit as you go** (`slice-8(docs-2): …`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`). **Stop
when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission system
(report it; don't work around it).

**Report** (under 500 words): commits; each item with its proof; the beta's places; the identifiers before and after;
the edge cases' new wording per id; each check's exit code; any rule broken.
