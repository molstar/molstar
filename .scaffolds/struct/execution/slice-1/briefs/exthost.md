# Lane EXTHOST: the extension host, headless

**Model**: strong (the extension contract every slice-3 lane builds on). **Base**: `struct-viewer` (`git reset --hard
struct-viewer` first, then `git log --oneline -1` shows the head commit your launch names, or a later one; stop
otherwise). Branch `struct/exthost`. Starts after DATA's merge. Beside you: TOOLS, ADAPTER.

**Why**: stage B, wave 6 ([plan](../plan.md)); [extensions.md](../../../design/extensions.md) (host, headless),
[composition.md](../../../design/composition.md) (An extension; Lazy features and extensions). Rows F-COMPOSE-5, 6;
F-LOAD-10, 12.

**Read first**: extensions.md (Two entries, Lazy loading, The engine hook, Sessions, Commands, The places); composition.md
(An extension, Lazy, Creation and disposal); [session.md](../../../design/session.md) (The v5 translator: per extension);
the code mocks `code/api/extensions.ts`, `code/examples/extensions.ts`.

**Items**, a commit at each:

1. **Lazy stubs**: first use loads the extension, checks it against its stub, replays the call; failure restores the
   stub and a later call retries (F-COMPOSE-5). Proof: `extensions/_test/lazy.test.ts` with a stand-in extension.
2. **All or nothing**: a failed activation undoes what it registered. Proof: a test.
3. **`engine` and `engineHook`** with the registrar. Proof: tests.
4. **Session kinds and v5 translators per extension**, registered through SESS's language. Proof: tests.
5. **Mount at runtime** returning its removal (F-COMPOSE-6); lazy owners of formats (F-LOAD-10) through DATA's
   registry. Proof: tests.
6. **Each place's contract as a model** (headless), tested with the stand-in. Proof: tests.
7. **Spec sections**: extensions' plugin rows. Proof: the sections.

**How**: module state (registries): three quick runs, one shuffled; a stand-in extension in `_test/`, never a real one
(slice-3's); probes on the extension entry's types.

**Where**: a worktree on `struct/exthost`. Touches `src/extensions/`. Hot files never touched; `spec.ts` lines in your
report. Never touch the network.

**Checks**: `pnpm test:unit packages/struct/plugin` three times, one shuffled; `npx tsc -b`; `pnpm lint`;
`pnpm format:check`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused.

**Report** (under 500 words): commits; each item with its proof; checks; `spec.ts` lines; drift and followups.
