# Lane TRIM: headroom for the plugin's minimal bundle and the app's start

**Model**: fast (a closed list: lazy-load, split, measure; no design changes). **Base**: `struct-viewer` at the
orchestrator's head (`git reset --hard struct-viewer` first, then `git log --oneline -1` shows `fb84d1301` or later;
stop otherwise). Branch `struct/trim`. HOVER-PERF runs beside you (the hover feature and its step path: don't touch it).

**Why**: slice-4's plan, stage 1 (the fix slice). The plugin's minimal bundle is at +146.8 of +147 kB; the app's start
was raised three times in slice-3 (now 4,941,445 of 4,945,000 B); the files below are past 800 lines. Slice-2's
`fixes.md` › Slice-4: "the reporting catalog … could load with the first report", `behaviors/registry.ts`. Slice-3's
fold-back B4: an extension's stub costs at most 2 kB of the app's start (extensions.md › Lazy loading).

**Read first**: `packages/struct/AGENTS.md`; the plugin `_spec` sections on reporting and behaviors (find them by the
files below); extensions.md › Lazy loading; `packages/struct/_measure/sizes.mjs` and `apps/struct-viewer/package.json`
› budgets; the instance's module-size rule (800 a question, 1500 a failure).

**Items**, a commit at each:

1. **The reporting catalog lazy**: `packages/struct/plugin/src/reporting/codes.ts` (1,412 lines, eager): the codes
   (ids, severities) stay eager, the message texts load with the first report that needs one; a report before they load
   still says something useful (its code), then its text. Proof: `sizes.mjs` before/after (minimal bundle ≥ 1.5 kB
   headroom is the target); reporting tests green; a test that a report raised before the texts load gets its text.
2. **`behaviors/registry.ts` split** (806 lines) by kind, the public exports unchanged. Proof: tests green; the file
   under 800 lines; `check:workspace` green.
3. **The stubs' start cost**: measure each extension stub's bytes in the app's start (Assembly symmetry, command
   language, Model Archive with its glyph and the sanitiser it pulled, video export); trim any past 2 kB (move code into
   the lazy part). Proof: a per-stub table in the report; the app's start ≤ 4,940,000 B (the plan's target; report the
   number either way).
4. **The other files past 800 lines**: `packages/struct/plugin/src/plugin.ts` (842),
   `features/sequence/runtime.ts` (817), `packages/struct/storybook/src/_stories/design/visual-language.stories.tsx`
   (1,287): split where a cut is natural, else a one-line reason at the top of the file. Proof: `file-size.ts` output.

**How**:
- **minimal code**: moves, not rewrites; keep identifiers and public exports; no behaviour change.
- **lazy parts awaited**: a test over a lazily loaded text awaits it.
- **a rewrite keeps its identifiers**: list the exported names of each split file before and after; none gone.

**Where**: a worktree at `.claude/worktrees/trim` (made and installed by the orchestrator). Touches reporting,
behaviors, the stubs' entries, the files above; out of scope the hover feature, Seq*'s band, any design. Headers per
`AGENTS.md` (`@author David Sehnal <david.sehnal@gmail.com>`, years to 2026). Hot files never staged: the lockfile,
manifests (a package.json export entry you need: ask in the report), configs, `.scaffolds/`, `.v6/`,
`packages/struct/TODO.md`. Never `git stash`. Write only in your worktree and your own temporary space. Never touch the
network.

**Checks**, each its own command, green only on exit 0 with a non-zero test count, every test run with
`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`:
`pnpm test:unit packages/struct packages/extensions/model-archive packages/extensions/video-export
packages/extensions/assembly-symmetry packages/extensions/command-language apps/struct-viewer` (the excludes);
`npx tsc -b`; `npx tsc -p packages/struct/storybook/tsconfig.json`; `pnpm lint`; `pnpm format:check`;
`pnpm check:workspace`; `node packages/struct/_measure/sizes.mjs`; `pnpm -C apps/struct-viewer build`;
`node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/struct`. Already red at the base: name it.

**Commit as you go**: each item committed before the next.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 500 words): commits; each item with its proof; each check with its exit code and test count; the
sizes before and after (minimal bundle, start, single file); the stub table; exports before and after for each split.
