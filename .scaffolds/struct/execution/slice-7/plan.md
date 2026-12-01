# Plan: slice-7

Work id `slice-7`. Written at slice-6's close (draft, for the author). The author, 2026-12-01: "lets prepare the foldback
and slice 7 plan (the packages/{ai,sequences/prism} remove adn then we can do pollish slice 8 if needed or we leave it
for next PR"; earlier: "slice 7 will be removing packages/{ai, sequences, prism} (plus the prism-related extensions)";
"after removal of packages/sequences ... seq's seqx gets renamed to jsut @molstar/seq and the header in stroybook drops
the (next) for seq*"; "yes, drop the x from each package"; "and remove prism in the slice 7" (the deploy).

The input: slice-6's `plan.md` row for slice-7, its fold-back (merged into the method before slice-7 starts), and what
was checked at this plan (2026-12-01, below). The loop is slice-6's with its fold-back.

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| slice-1 … slice-6 | the plugin, the views, all 12 extensions, hosts, docs | built |
| **slice-7** (this) | Prism and its packages removed; Seq* (next) is Seq* | delete Prism, `packages/ai`, the old Seq*; rename `@molstar/seqx-*` → `@molstar/seq-*`; one wide run |
| slice-8 | the last review and fixes | one more review (the author's look and a fresh strong one over the whole viewer), the edge cases not built or doubtful (Struct*'s TODO), and the final fixes; then the PR |

## What was checked (2026-12-01)

- **Who depends on the removed packages** (outside them): `@molstar/ai` — only Prism (`packages/prism/assistant`,
  `viewer`). The old Seq*'s `@molstar/seq-*` (core, viewer, nightingale, scripts, storybook) — nothing outside
  `packages/sequences` and Prism. `@molstar/prism-*` — nine extensions (anvil, assembly-symmetry, command-language,
  geo-export, kinemage, model-archive, model-export, video-export, zenodo: their `prism-*` exports, ten in all),
  `apps/prism-viewer`, `examples/minimal-prism-viewer`, and **two examples that are not Prism's: `examples/bond-providers`
  and `examples/mvs-stories`** (ported to the struct viewer: Gate 0).
- **Elsewhere**: `scripts/deploy.js` (`prism/`), `storybook/packages.ts` (Prism's registrations), `.github/workflows/
  node.yml`, `scripts/workspace/inventory.json` (12 entries), the root `tsconfig.json` references, `vitest.config.ts`
  (the excludes and `packages/prism/**` filters every run uses), the docs site (`apps/docs`: 6 pages mention Prism),
  `AGENTS.md` (the table's Prism and AI rows), `.v6/` designs and plans that describe Prism.
- **The names**: the old Seq* holds `@molstar/seq-core`, `-viewer`, `-storybook`: the rename can only take them after
  the old Seq* is gone, in the same slice, after the removal merges.

## Lanes

One at a time (the fold-back's B3: two at most, and these touch the same shared files: the inventory, the references,
the lockfile, `storybook/packages.ts`, `vitest.config.ts`).

| Lane | Model | What |
|---|---|---|
| **REMOVE** | strong | Delete `packages/prism/*`, `apps/prism-viewer`, `examples/minimal-prism-viewer`, `packages/ai`, `packages/sequences`; the extensions' Prism parts (their `prism-*` files and exports, `@molstar/prism-*` dependencies, their tests and stories); `examples/bond-providers` and `examples/mvs-stories` ported to the struct viewer first (Gate 0: what each shows, kept, on `@molstar/struct-viewer`; their look in the built example), then Prism deleted; Prism out of `scripts/deploy.js`, `storybook/packages.ts`, CI, the inventory, the references, `vitest.config.ts` (the `packages/prism/**` filter and anything only Prism used), Biome's blocks; the docs site's Prism pages and `AGENTS.md`'s rows; `.v6/` designs and plans that describe Prism and the AI harness deleted (Gate 0), links to them fixed; a `.v6/plans/breaking-v6-changes.md` entry (the packages gone). Checks: the whole quick and medium lanes, `check:workspace`, `npx tsc -b`, `pnpm build`, `pnpm deploy:local` (the deploy without `prism/`) |
| **RENAME** | Sonnet | `@molstar/seqx-*` → `@molstar/seq-*` in each package (core, viewer, ext-rondo, examples, storybook: the x dropped), every import, export map, inventory entry and reference; Storybook's `Seq* (next)` group → `Seq*` (`storybook/packages.ts`, `preview.ts`'s sort, the docs pages' titles and links, the docs test's story ids); `packages/seq`'s AGENTS.md and specs' names; the test command's excludes that named the old Seq*. Checks: as REMOVE's |

After RENAME, **CHECKS** (Sonnet): the fold-back's checks: a v5 tree parity test (a load's transformer chain in v5's
plugin and Struct*'s, compared by kind and order); `pinnedBy` in `inventory.json` read by `merge-checks.mjs` (a
package's stories and pins run when it changes); the app's byte budgets in a file per entry a lane adds to.

Then the close: the wide run (`merge-checks.mjs --full`), the quick lane's time, the record.

## Gate 0 (the author)

1. The lanes as listed: REMOVE, then RENAME.
2. ~~`examples/bond-providers` and `examples/mvs-stories`~~: ported to the struct viewer (the author, 2026-12-01: "Port
   to struct viewer").
3. ~~The `.v6/` designs and plans that describe Prism and the AI harness~~: deleted (the author, 2026-12-01: "delete
   them").
4. ~~Slice-6's fold-back~~: merged (2026-12-01).

## Not in slice-7

- SEQ-LOCI (a separate PR, the author).
- Polish and the last review: slice-8 (the author, 2026-12-01: "we can finalize this slice and do the remove, and then
  we do slice 8 with one more review and final fixes").
