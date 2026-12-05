# Lane PUBLIC: the plugin's public surface, the minimal bundle's room

**Model**: strong (the package's public API and a public-API change). **Base**: `struct-viewer` (`git reset --hard
struct-viewer` first, then `git log --oneline -1` shows the head commit your launch names, or a later one; stop
otherwise). Branch `struct/public`. Beside you: CMDS (`packages/struct/plugin` features and commands) and FORMS
(`packages/ui` params form).

**Why**: slice-2, stage A, wave 1 ([plan](../plan.md), Gate 0's Re-plan line, 2026-11-26: "As recommended"). G-11
(the root exports less than a host needs), G-12 (the minimal bound is full: +139.9 of +140 kB), G-6's answer (the
root without the default spec, a public-API change), the fold-back's B9 (a root-only probe) and B2 (the origin sweep,
`packages/struct/TODO.md`).

**Read first**: `../slice-1/gaps.md` G-6, G-11, G-12; `../slice-1/foldback.md` B2, B9; `.scaffolds/struct/design/`
composition.md (the spec, the root), plugin-context.md (bundle budgets), security.md (origins); the plugin's
`_spec/README.md`; `src/index.ts`, `spec.ts`, `spec-default.ts`, `spec-minimal.ts`; the measure
`packages/struct/_measure/sizes.mjs`; the precedent names sheet `../../slice-0/briefs/names.md`; the code examples
`packages/struct/storybook/src/_stories/design/code/examples/`.

**Items**, a commit at each:

1. **Trim the minimal bundle first** (G-12): the snapshots and audio stubs and anything else the minimal entry carries
   that a minimal host never runs made lazy or moved to the default spec; the codes' text by chunk if it pays. Proof:
   `node packages/struct/_measure/sizes.mjs`'s `plugin, minimal` row with room (state the kB), before item 3.
2. **The names sheet**: every name a host writes at the root (NAMES-style: the name, what it is, where it lives, type
   or value), in the plugin's `_spec/` (a section of its own). It includes `Ref`, `SceneKind`, `SessionKind`,
   `V5Translator`, `StructBehavior`, `Bindings`, `BehaviorParams`, `AssetManagerProvider`, `component`, `repr`,
   `StructPreset`, `PluginRegistryEntry`, `loci`, the stock formats and presets as values. Proof: the section.
3. **The root per the sheet, without the default spec** (G-6): `@molstar/struct-plugin` exports the types, the
   minimal spec, `createStructPlugin` and the sheet's names; the default spec and its features from
   `@molstar/struct-plugin/default` (a `default.ts` module under the existing `./*` export); every in-repo importer
   moved. The minimal measure entry imports the root. Proof: `sizes.mjs` rows (minimal through the root still under
   +140), `tsc -b`, the importers by `grep`.
4. **A root-only probe** (B9): `src/_test/api-root.ts` (type-checked, not run) writes a host's code against
   `@molstar/struct-plugin` and `/default` only, with `@ts-expect-error` negatives for names that must not be at the
   root (the default features). Proof: the file in `tsc -b`.
5. **The examples import the root only**: the storybook's code examples rewritten off deep subpaths; their shapes as
   built (G-11's list: `Look.with` presets, registry-entry formats, `colorParams.carbon`). Proof:
   `npx tsc -p packages/struct/storybook/tsconfig.json`, a `grep` showing no `@molstar/struct-plugin/<deep>` import
   in the examples.
6. **The origin sweep test** (B2, TODO): one test over every read path and reaction judged by the origin of the run
   that caused it (loads, a file's locations, archives, behaviors' state triggers, streaming, links, replayed lazy
   calls), a row each; the TODO line removed (report it: the TODO is a hot file). Proof: `src/_test/origins.test.ts`.

**How**:
- **host neutral**: the app's composition and the viewer are not yours; nothing in `packages/struct/viewer` or apps.
- **minimal code**: re-export, never wrap; a file past 800 lines is a question in the report, past 1500 a failure.
- **its performance representative**: the sizes rows above; nothing on a frame's path changes.
- Commands are CMDS's: don't add or change commands; a name CMDS adds reaches the root at the merge.
- A public-API change past item 3 stops the lane and comes to the author.

**Where**: a worktree on `struct/public`. Touches `packages/struct/plugin/src/{index,spec,spec-default,spec-minimal,
default}.ts`, the snapshots and audio features' stub entries, `src/_test/api-root.ts`, `src/_test/origins.test.ts`,
`_spec/README.md` (the names section), `packages/struct/_measure/`, the storybook's `design/code/examples/` and
importers item 3 moves. Out of scope: features' commands (CMDS), `packages/ui` (FORMS). Headers: the repository's rule
(`@author` of the git user, year range to 2026). Hot files never staged: the lockfile, manifests, configs, the work
folder, `.v6/` (changelog and breaking-changes texts in the report), `packages/struct/TODO.md`. Never `git stash`.
Write only in your worktree and your own temporary space. Never touch the network.

**Checks**, each its own command from your worktree's root, green only on exit 0 with a non-zero test count; every
test run filtered and always with
`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`:
`pnpm test:unit packages/struct <excludes>` (three times, one with `--sequence.shuffle`: module state);
`npx tsc -b`; `npx tsc -p packages/struct/storybook/tsconfig.json`; `pnpm lint`; `pnpm format:check`;
`pnpm check:workspace` (read past the unbuilt-`lib/` lines); `node packages/struct/_measure/sizes.mjs` (read the rows).
Already red at the base: name it, don't fix it.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 600 words): commits; each item with its proof; each check with its exit code and test count; the
sizes rows before and after; assertions deleted, skipped or weakened, and every changed expectation with why; what you
left out; drift, gaps and followups; the changelog and breaking-change texts; what to look at.
