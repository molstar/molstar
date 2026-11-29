# Lane DATA-FIX: data and messages, five small fixes

**Model**: fast (a closed list of small fixes, each named with its place). **Base**: `struct-viewer` at `098da78bd` or later
(the worktree is made at the head; confirm `git log --oneline -1`). Branch `struct/data-fix`. ORDER-FIX runs beside
you (test-order and flaky tests: not these features).

**Why**: slice-4's plan, stage 4 (the fix slice, its queue frozen: the author, 2026-11-29, "Yes, as recommended"). Each
item is a line of slice-2's `.scaffolds/struct/execution/slice-2/fixes.md` › Slice-4, carried: read its line first.

**Read first**: root `AGENTS.md`; `packages/struct/AGENTS.md`; the plugin `_spec` sections each item touches;
`.scaffolds/struct/design/reporting.md` › Language (messages say what happened in the person's words).

**Items**, a commit at each, a test each red on the parent:

1. **Format sniffers log errors on a truncated BinaryCIF header** (fixes.md line ~36): the sniffers fail quietly on a
   short or truncated input (no console error, the next sniffer tried). Proof: a test with a truncated header.
2. **A refused read past `maxBytes` loses its reason** (line ~52): the message names the limit and the size ("…larger
   than the 50 MB this viewer reads"), not "nothing was read". Proof: a load test's message.
3. **`state.run-action`/`state.apply` bad params before the lazy part loads** are refused `invalid`
   (`struct.state.bad-params`), as after it loads (line ~32): `check` awaits or reads the part's definitions.
   Proof: a test before the load.
4. **A level drag's end says "'Isosurface' is so already"** (line ~26): the release of a drag that moved the level is
   silent, or says the drag's one result. Proof: a test of the drag's runs and the status line.
5. **The confidence track's band edges** (line ~22): one rule for the band and the 3D theme at exactly 90, 70 and 50
   (`packages/extensions/model-archive/src/struct/track.ts` vs the pLDDT theme's "above"): use the theme's own rule.
   Proof: a test at 90, 70, 50 both ways.

**Where**: a worktree at `.claude/worktrees/data-fix`. Headers per `AGENTS.md`
(`@author David Sehnal <david.sehnal@gmail.com>`, 2026). Hot files never staged: lockfile, manifests, configs,
`.scaffolds/`, `.v6/`, `packages/struct/TODO.md` (say what to change). Never `git stash`. No network. No browser.

**Checks**, each its own command, green only on exit 0 with a non-zero count, every test run with `--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`:
`pnpm test:unit packages/io packages/struct packages/extensions apps/struct-viewer`; `npx tsc -b`; `pnpm lint`;
`pnpm format:check`; `pnpm check:workspace`; `node packages/struct/_measure/sizes.mjs`;
`pnpm -C apps/struct-viewer build` (start ≤ 4,915,000, single file ≤ 8,625,000: report both).

**Commit as you go.** **Stop when** green, or a check fails twice after a fix, or a step is refused (report it).

**Report** (under 400 words): commits; each item with its proof and red run; checks with exit codes; sizes; the
fixes.md and TODO lines to tick; the changelog text if user-visible.
