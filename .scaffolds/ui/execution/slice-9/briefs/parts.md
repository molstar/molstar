# Lane PARTS: small gaps of shared parts

**Model**: strong (command fields read by every app; eight parts). **Base**: the integration branch. Nothing else in
`packages/ui` beside you.

**Read first**: `packages/ui/AGENTS.md`; this work's plan; the sources' rows N32–N39; the `_spec/` of commands, params,
select, tree, status and stage, each before its item.

**Items**, a commit each:

1. **N32** `listed: false`: out of browsing, search, suggested and recent; the key, `run` and the keys help as they are.
2. **N33** `repeats: true`: run at each repeated keydown, dropped while its run before is in flight.
3. **N34** `placeholder` on `NumberField`: muted, never a value, announced as a placeholder.
4. **N35** the generated rows on `Row`'s column and baseline, a note under its value. Proof: the browser tier if it runs
   offline here, else the computed rules and a story, said in the report.
5. **N36** `openGroups` and `placement` on `Select`; over the field by default.
6. **N37** the tree's scroll kept when the focus comes back from a layer it opened; Tab into it as today.
7. **N38** a cut message's tip whole, then "Show log"; uncut, as today.
8. **N39** the bottom row: the chips yield first, then the status, never the corner; nothing overlaps.

Each with its quick test, its story where something drawn changes, and its `_spec/` rule. Every app that composes a
changed part found by a search (`packages/struct`, `packages/seq`), and what changes there named.

**How**: read the plan's Gate 0 answers (its last lines) before the first item; reuse `@molstar/core`'s helpers before
writing one; files within §module-size; every new test fails on the item's parent; no host of the package named in code,
comments, tests, specs or commit messages, and no scaffold path or `§` id in code; a spec line is a rule and its reason.

**Where**: the worktree the launch names, on its branch; write nowhere else but your own temporary space. Headers: the
Mol\* header with 2026 and `@author David Sehnal <david.sehnal@gmail.com>` after the existing ones. Hot files never
staged: the lockfile, manifests (one needed is named in the report), `.v6/changelogs/`, `TODO.md`, the work folders. Never touch the network.

**Checks**, each through the lock the launch names, its exit code read: the touched folders' tests (`vitest run
<folders>`), the consumers' tests, `npx tsc -b` once at the end, `pnpm lint`, `pnpm format:check`. Not the whole quick
lane.

**Stop when** the checks are green, or one failed twice after a fix, or a step is refused.

**Report** (under 500 words): commits; each item with its proof and its failure on the parent; checks with exit codes and
counts; consumers whose behaviour changed; changed expectations with why; what you left out; drift and followups; the
changelog bullets.
