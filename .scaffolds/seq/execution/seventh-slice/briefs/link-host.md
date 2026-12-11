# Lane LINK: the host link, the structure link one caller

**Model**: strong (a design's core: the link's mechanism, moved under a generic type, its guarantees kept). **Base**:
`claude/seq-seventh-slice-282530` at the orchestrator's head (`git checkout -B seq7/link claude/seq-seventh-slice-282530`
first, then `git log --oneline -1` shows the GATE 1 commit or later; stop otherwise). Beside you: FOLD (the tracks and
text layouts' sections, the language, the viewer's folds). Never edit `packages/seq/core/src/lang/`, the layouts, or
`viewer/src/behaviors/`; FOLD owns them.

**Why**: the seventh slice's plan, Stage 1. A host whose objects are not a structure viewer's links them to Seq\* with
the structure link's guarantees, giving only two maps (the author, 2026-12-10: "as recommended"). Application-level
need restated generically: no host's words anywhere (the stories' fake objects are "items" or "regions").

**Read first**: `.scaffolds/seq/design/structure-syncing.md`, Wiring and "A host's own objects" (H1–H3), Configuration,
In the specs; `packages/seq/viewer/_spec/README.md` › Structure link; the code `packages/seq/viewer/src/link-structure.ts`,
its tests `viewer/src/_test/link-structure.test.ts`, the stories `storybook/src/_stories/features/structure-link/` and
`storybook/src/_stories/examples/_test/link-structure*.ts`; Struct\*'s caller
`packages/struct/plugin/src/features/sequence/runtime.ts` and its test `_test/headless-entry.test.ts`.

**Items**, a commit at each:

1. **The pure move**: the mechanism of `link-structure.ts` (owner, echoes, one selection message a frame, pending on
   `nodeVersion`, stale hover by `at`, channels, the disposer and the ends) into `viewer/src/link-host.ts` as
   `linkHost<T>(viewer, side: HostSide<T>, map: HostMap<T>, options?)`; `HostMap<T>` is `toHost(location, limits) →
   { target: T | null; pending?: boolean }`, `fromHost(target: T) → Location`, `same?(a, b)` (default `===`).
   `linkStructure` becomes `linkHost(viewer, side, structureMap(viewer, options), options)` with `structureMap` holding
   `toUnits`, the shown systems' `fromUnits`, `complexes`, `ligand` and `same` by `locationsEqual`. Its signature,
   types and exports unchanged. Proof: `viewer/src/_test/link-structure.test.ts` and the structure-link stories' tests
   pass unchanged (no expectation touched); `link-structure.quick.ts` not grown.
2. **A fake host's tests** (`viewer/src/_test/link-host.test.ts`): targets are arrays of item ids (one Location to many
   items, many to one), `same` by array content; one test a guarantee: echo both ways (EC-141 for the owner), a stale
   hover dropped (`at`), the size gate (`over: 'skip'` against a coarse form read by `toHost` from `limits`, EC-167), a
   pending target held and sent again on `nodeVersion` (EC-169), one selection message a frame, the disposer clearing
   both ends once (and the `signal`). Each shown failing with the guarantee's line removed, recorded in the report.
3. **The entry and the spec**: `@molstar/seq-viewer/link-host` (through the package's existing `./*` export; check it
   resolves, name any manifest change needed in the report), re-exported from `viewer/src/headless.ts` beside
   `linkStructure`; the viewer spec's Structure link split: `## Host link` (the mechanism, H1 and H3, its options table)
   and `## Structure link` (its map, H2, its own options). Proof: the spec sections; a headless-entry import in a test.
4. **The story** `Features/Host link` (`storybook/src/_stories/features/host-link/`): a list of fake items beside a
   short sequence (each item a range), hover and selection both ways, an item mapped to two ranges and a range to two
   items; its headless twin on a fake clock composing it as the story does. Proof: the twin's test; the story renders.

**How**:
- **host neutral**: the host's targets and equality are the host's; the link never guesses identity;
- **two consumers**: `linkHost` tested with the structure map (the existing tests) and the fake host's map;
- **minimal code**: a move, not a rewrite; `link-structure.ts` shrinks to its map and its options;
- **its performance representative**: `link-structure.quick.ts` (the link's hover) not grown;
- **Struct\***: its plugin calls `linkStructure` (`packages/struct/plugin/src/features/sequence/runtime.ts`): unchanged
  outside; its tests run in this lane.

**Where**: a worktree on `seq7/link`. Touches `packages/seq/viewer/src/link-*.ts`, `viewer/src/headless.ts`,
`viewer/src/_test/link-*`, `viewer/_spec/README.md` (the two link sections only), the storybook's `features/host-link/`.
Headers per the root `AGENTS.md` (`@author David Sehnal <david.sehnal@gmail.com>`, the year range to 2026). Hot files
never staged: every `package.json`, the lockfile, `.v6/changelogs/`, `packages/seq/TODO.md`, `storybook/packages.ts`,
`packages/seq/_measure/sizes.mjs`, `.scaffolds/`. A change to `packages/ui` or `packages/core` stops the lane. Never
the network; `pnpm install --offline` only.

**Checks**, each green on exit 0 with a non-zero count: `pnpm install --offline`; `npx tsc -b` (once `--force` at the
start); `pnpm lint`; `pnpm test:unit packages/seq packages/struct`; `node packages/seq/_measure/sizes.mjs` (headless +1 kB
at most, default and minimal +3 kB); `pnpm check:workspace`.

**Commit as you go**; never merge, never push. Commit messages end with
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

**Stop when** green, or a check fails twice after a fix, or a permission is refused.

**Report** (under 500 words): commits; each item with its proof; each check with exit code and count; the size rows
before and after; expectations changed (none expected); manifest needs; drift, gaps, followups; the changelog text;
what to look at in the story.
