# Lane MATH: geometry to share

**Model**: strong. **Base**: the integration branch. Nothing else in `math/` or `data/` beside you.

**Read first**: this work's plan; the sources' rows C3–C7; `math/geometry/lookup3d/grid.ts`, `primitives/ray3d.ts`,
`data/util/hash-functions.ts`; a test of each for its conventions.

**Items**, a commit each:

1. **The signatures**: `drafts/geometry.md` in this work folder (the one file of it you write): each export as a type,
   who in this repository would call it or none, its edge cases.
2. **C3** `keyedUniform`, `Quat.fromKeyedUniform`.
3. **C4** `SphereGrid`: inserts, `overlaps(x, y, z, r, gap)`; mixed radii; no allocation in a query.
4. **C5** a polyline simplified and resampled, 2D and 3D.
5. **C6** a ray against a mesh, with a lookup for a large one.
6. **C7** a ray marched on a sampled distance grid.
7. **The spec**: the rules where core's `_spec/` folders hold geometry's, or the files' headers where none does, said in
   the report.

Each against a brute-force oracle over seeded cases (quick, small); C4's and C6's queries at 100 k items as `itWithin`.
C6 and C7 are cut, not rushed, if they do not settle.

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
