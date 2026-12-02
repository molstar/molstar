# Lane CORE-POLICY: the asset policy and the archive bounds into `@molstar/core`

**Model**: fast (a move with a closed list of names and named outputs). **Base**: `struct-viewer` at the orchestrator's
head (`git reset --hard struct-viewer` first). Branch `struct/core-policy`. Beside you: wave 2 (QUERIES, NAMES's round
2; disjoint files).

**Why**: slice-0, stage 2 ([plan](../plan.md); [slicing.md](../../foundations/slicing.md), "slice-0": CORE-POLICY). One
policy for Seq\* and Struct\*: slice-1's read policy (SEC-STORE) builds on it ([packages.md](../../../design/packages.md),
What `@molstar/core` gains; [security.md](../../../design/security.md), The asset policy, Consequences).

**Read first**: the two designs above; `packages/seq/core/src/context/assets.ts` and `packages/seq/core/src/data/archive.ts`
with their tests (`context/_test/headless-policy.test.ts`, `range-policy.test.ts`, `data/_test/archive.test.ts`); Seq\*'s
spec sections they follow (`packages/seq/core/_spec/README.md`, "Context" Ports and "Data" Archives); core's
`util/assets.ts` and its spec (`packages/core/src/util/_spec/assets.md`); the plan's Gate 0 answer 5 (move, no
re-export).

**Items**, a commit at each:

1. **The policy into core** at `packages/core/src/util/assets-policy.ts`: `AssetPolicy`, `BrowserAssetPolicy`,
   `HeadlessAssetPolicy`, `headlessAssetPolicy`, `rootUrl`, `checkLocation`, `AssetRefused`, `policyAssets`, and the
   reader interface it returns (`AssetReader`, today in Seq\*'s `data/protocol.ts`: generic, so it moves with it; Seq\*'s
   protocol imports it). `utf8Length` goes to core's `util/` only if nothing in core has it already. Proof: the module and
   its tests moved to `packages/core/src/util/_test/`, passing.
2. **The archive's bounds into core** at `packages/core/src/data/archive.ts`: `ArchiveLimits`, `DefaultArchiveLimits`,
   `checkArchiveName` and the zip reader's bounds (the central directory read and checked before an entry is inflated,
   EC-91). Seq\*'s archive format (`index.json`, `spec.json`, `ArchiveKind`, the spec bounds, `readArchive`,
   `writeArchive`) stays in Seq\* and calls core's bounds. Proof: the bounds' tests in `packages/core/src/data/_test/`,
   Seq\*'s `archive.test.ts` passing unchanged against the split.
3. **Seq\* imports them from core**: every import in `packages/seq/**` (sources, tests, the storybook's `support/`) moved
   to `@molstar/core/util/assets-policy` and `@molstar/core/data/archive`; Seq\*'s exports of the moved names removed (Gate
   0, 5). Proof: a grep of the moved names' old paths finds nothing; `pnpm test:unit packages/seq` green.
4. **Specs**: core's `util/_spec/assets.md` gains the policy's section and core's data spec the archive bounds (where
   core has no data spec, a section in `util/_spec/assets.md`); Seq\*'s spec sections say the policy is core's and cite
   core's section. Proof: the sections by name.

**How**:
- **a move, no behaviour change**: the code moves as it is; a test's expectation changes only for an import path. Names
  stay (NAMES does not cover them; they are Seq\*'s agreed names).
- **reuse**: core's `util/assets.ts`, `util/zip/` as they are; no second copy of anything.
- **minimal code**: each moved file under 800 lines (§module-size).
- **the policy stays generic**: the per-origin policy of security.md (`StructSecurityPolicy`) is slice-1's (SEC-STORE),
  built on this; nothing of it here.

**Where**: a worktree on `struct/core-policy`. Touches `packages/core/src/util/assets-policy.ts`,
`packages/core/src/data/archive.ts`, their `_test/` and `_spec`, `packages/seq/core/src/context/`,
`packages/seq/core/src/data/archive.ts`, `data/protocol.ts`, the imports across `packages/seq/**`. Out of scope: Struct\*'s
policy, any behavior change. Headers: the moved files keep their authors and years and gain yours (the root `AGENTS.md`
rule). Hot files never touched: `packages/core/package.json` (an export entry, if `./*` does not cover the new paths),
`packages/seq/*/package.json`, the lockfile, `.v6/changelogs/` (the `core-assets-policy.md` text: in your report), the
work folder. Write only in your worktree and your own temporary space. Never touch the network.

**Checks**, each its own command, green only on exit 0 with a non-zero test count: `pnpm test:unit packages/core/src/util
packages/core/src/data packages/seq`; `npx tsc -b`; `pnpm lint`; `pnpm format:check`; `pnpm check:workspace`; `pnpm -s -C
packages/seq/core size` (not grown). Already red at the base: name it, don't fix it.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused (report the action
and why; don't work around it).

**Report** (under 400 words): commits; each item with its proof; each check with its exit code and test count; every
changed test expectation with why; the sizes before and after (core's entry, Seq\*'s `size`); the hot-file lines you need;
the changelog text; a name that would not split cleanly (a drift note).
