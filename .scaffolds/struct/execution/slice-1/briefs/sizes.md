# Lane SIZES: the seq viewer's size green; ui's and Struct\*'s size commands

**Model**: fast (a closed item list, named outputs; two ports of existing scripts). **Base**: `struct-viewer`
(`git reset --hard struct-viewer` first, then `git log --oneline -1` shows the head commit your launch names, or a later
one; stop otherwise). Branch `struct/sizes`. Beside you: GROUP, ENGINE (disjoint files).

**Why**: slice-0's fold-back B4 (a Measurements row names a command, written before the lane that grows the number) and
B5 (a check red at the base gets an owner) ([foldback.md](../../slice-0/foldback.md)); the plan's Gate 0 answers 6–8.
GROUP's size row needs ui's command; every Struct\* lane's bundle row needs Struct\*'s
([plugin-context.md](../../../design/plugin-context.md), Performance: the bundle budget).

**Read first**: `packages/seq/_measure/sizes.mjs` (the shape to follow); slice-0's
[measurements.md](../../slice-0/measurements.md); the spike's `spike/measure-bundle.mjs`, `bundle-entry.ts`,
`bundle-entry-default.ts`, `spec.ts` (`git show struct/spike:spike/<file>`); [packages.md](../../../design/packages.md)
(Layers: the ui modules the plugin imports).

**Items**, a commit at each:

1. **The seq viewer's size green**: "the viewer, default" is 1,592.8 kB against < 1,592.0 kB at the base. Find what
   grew (slice-0's CORE-POLICY moved the policy into core); trim or lazy-load first; else raise the bound with its
   cause in the comment above the bounds (the bounds' own rule: measured size and about 10 % room only at a slice's
   close; a raise here names this cause). Proof: `node packages/seq/_measure/sizes.mjs` with no FAIL row.
2. **`packages/ui/_measure/sizes.mjs`**: entries for the headless models `@molstar/struct-plugin` imports (`commands`,
   `history`, `log`, `status`, `forms`) and `commands` alone; minified and gzipped, a table against bounds set at
   today's sizes with about 10 % room. Proof: the script's table at the base.
3. **`packages/struct/_measure/sizes.mjs`**: the bare engine's minimal and default entries (ported from the spike),
   rows for the plugin's minimal and default entries that report "not built" until `plugin-minimal.ts` and
   `plugin-default.ts` exist beside it (CORE adds them), and the plugin's rows judged as growth over the engine's
   (≤ +120 kB minimal, ≤ +350 kB default gzipped). Proof: the table at the base (the engine near 1,031 / 1,266 kB).

**How**: reuse Seq\*'s script's helpers by copying its shape, not importing across packages; `@molstar/*` resolved
through the `molstar-src` condition; no network. A `size` script for `@molstar/ui` goes in your report (hot file).

**Where**: a worktree on `struct/sizes`. Touches `packages/seq/**` (only what item 1 needs), `packages/ui/_measure/`,
`packages/struct/_measure/`. Headers: the root `AGENTS.md` rule. Hot files never touched: `package.json`s, the
lockfile, `.v6/`, the work folder. Write only in your worktree and your own temporary space.

**Checks**: the three size commands; `pnpm test:unit packages/seq` (if item 1 changed code); `npx tsc -b`; `pnpm lint`;
`pnpm format:check`; `node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/struct` after `git add`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused.

**Report** (under 400 words): commits; each item with its proof; the three tables; what item 1 trimmed or why it raised;
the `size` script lines; followups.
