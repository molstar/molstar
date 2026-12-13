# Lane SELECTION: one selection grammar in every list, a pick along a path

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/selection`. Beside you: KEYS
(`ui/keys`: `commands/`); you never edit its files. You own a new folder, `packages/ui/src/selection/`.

**Why**: every list selected its own way, and two lists and a canvas each kept a copy of the selection that drifted
(menus and selection, M2, M5).

**Read first**: `.scaffolds/ui/design/menus-and-selection.md` (all: M2 and M5 are yours; M1, M3 to know who calls you;
Defaults; Consequences' edge cases and performance; Matrix cells); `.scaffolds/ui/design/keys.md` K2 (`escape()`
returning false hands Escape on). The mock, as a reference only (never import it): `packages/ui/src/_stories/design/
mocks/selection/grammar.ts`, `breadcrumb.ts` (its path model), `_test/selection.test.ts`. The code: `commands/keys.ts`
(`KeyPlatform`, `chordFromEvent`), `commands/keymap.ts` (`typesText`: what a text field is), `state.ts` (the reactive
states the port uses). `@molstar/core`'s `data/int/` (`SortedArray`, `OrderedSet`) and `data/util/` before writing a
range helper.

**Items**, a commit at each; each new test shown failing on its parent (the module missing counts):

1. **`ListSelection<K>`** (`selection/list-selection.ts`, DOM-free) over a port `{ value: ReadonlyState<ReadonlySet<K>>;
   set(keys: readonly K[]): void; clear(): void }` and `rows: () => readonly K[]`, its only state the anchor; `click`
   (the app's `selectOne?` if given), `toggle`, `extend` (the shown rows from the anchor, the anchor kept; no anchor or
   an anchor filtered out acts as a click), `all`, `escape()` (clears; false when already empty). Proof: tests, every
   twin case of the mock's `selection.test.ts` for the grammar ported.
2. **`fromPointer(e)` and `fromKey(e)`**: an event to the call by `KeyPlatform.mac` (Mod is Cmd on a Mac, Ctrl
   elsewhere; Shift extends; Mod+A all; Escape); a text field's keys never taken (the same rule as the keymap's; if
   KEYS exports `fieldKeepsChord` or a `typesText` before you finish, use it after its merge, else keep a call into
   what exists today and say so). Proof: tests on both platforms.
3. **`PickPath<L>`** (`selection/pick-path.ts`, DOM-free): `steps`, `at`, the levels in order, `auto?(metric) → L`;
   `widen()`, `narrow()` moving `at` with no second click; with no pick, they set the level the next pick lands on;
   it never writes a selection. Proof: tests (a path × widen, narrow; the ends refuse; auto).
4. **Performance**: `selection/_test/list-selection.quick.ts` on the shared harness (as `shell/_test/dock-drag.quick.ts`
   does): `extend` over 100k rows is one `set` call and allocates nothing per row beyond the array it passes. Proof:
   `pnpm -C packages/ui test:perf` with its row; its baseline added to `src/_test/perf-baseline.json` with the reason.
5. **The spec**: `packages/ui/src/selection/_spec/README.md` (new): § 1 The grammar, § 2 A pick along a path, each a
   rule and its reason, the design's Configuration rows; the package's `AGENTS.md` or spec index if it lists the specs.
   Proof: the diff.

**How**: no app word in `packages/ui`; DOM-free modules import no DOM types beyond event-like shapes; headers on new and
modified files (year range 2026, `@author David Sehnal <david.sehnal@gmail.com>`). Nothing draws here (LISTS draws the
selection); nothing in Struct\*.

**Where**: a worktree on `ui/selection` (`.claude/worktrees/ui-selection`). Touches `packages/ui/src/selection/` and
the perf baseline. Hot files never staged: `pnpm-lock.yaml`, every `package.json` (name the export entries you need in
the report: `./selection/*` and `"./selection/_test/*": null`), `scripts/workspace/inventory.json`, `.v6/changelogs/`,
`.scaffolds/ui/`. Write only in your worktree and your own temporary space. Never touch the network. Never use `git
stash`.

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count; `npx tsc
-b --force` once at the start:

```sh
pnpm test:unit packages/ui packages/struct apps/struct-viewer packages/seq
pnpm test:medium
npx tsc -b
pnpm lint
pnpm format:check
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/ui
pnpm -C packages/ui test:perf
```

**Commit as you go**: each item committed before the next (`git commit -- <paths>`), messages `@molstar/ui selection:
…`, ending with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 400 words): commits; each item with its proof and how its test failed on the parent; the API added;
what `@molstar/core` had; each check with its exit code and test count; every perf row past its baseline; export
entries needed; the changelog text.
