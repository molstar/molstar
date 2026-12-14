# Lane READERS: bytes to plain data

**Model**: strong (formats' bytes, one union widened). **Base**: the integration branch. Nothing else in these folders
beside you.

**Read first**: this work's plan and [volume-maps](../../../design/volume-maps.md),
[annotation-lines](../../../design/annotation-lines.md); `packages/io/_spec/README.md`; the model scaffold's
`execution/slice-2/plan.md`; core's `execution/slice-6/plan.md` for C8 alone and `packages/core/src/util/_spec/`.

**Items**, a commit each:

1. **I1**: `reader/ccp4/parser.ts`, mode 6. Every reader of `getCcp4ValueType` and `TypedArrayValueType` found by a
   search; `servers/volume`'s packer per Gate 0's answer 3. Proof: both byte orders in `ccp4.test.ts`; a volume in
   model's test; the refused modes' messages.
2. **I2**: `parseInternal` awaits its slices. Proof: a handle of deferred reads; a handle whose read rejects gives a
   `ReaderResult.Error`.
3. **I3**: instance points and the unread lines as the result's warnings. The portal's field names cannot be confirmed
   offline: say so in the report. Model's particle list reads an instance point as a point, by its type, never by
   exclusion. Proof: `cryoet-ndjson.test.ts`, model's fixture tests.
4. **M2**: `getDensityServerGrid`, `volumeFromDensityServerData` written on it. Proof: equal volumes over three axis
   orders.
5. **M3**: the header's type and the cell and box URLs in model's `formats/volume/`; the plugin's names re-exported.
   Proof: the URLs as strings equal to the plugin's before; its streaming tests unchanged.
6. **C8**: `NetworkError` beside `HttpStatusError` in `util/data-source.ts`; an abort as today; what matched the
   `TypeError` found by a search. Proof: a rejected `fetch` stubbed.
7. **The specs and designs**: io's README (Readers: the contract), model's `formats.md`, core's util spec; the two
   designs' tables.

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
