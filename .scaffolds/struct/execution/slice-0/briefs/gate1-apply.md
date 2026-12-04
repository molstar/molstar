# Lane GATE1-APPLY: GATE 1's answers into the designs and the code mocks

**Model**: strong (design text and API types). **Base**: `struct-viewer` at the orchestrator's head (`git reset --hard
struct-viewer` first). Branch `struct/gate1-apply`. Beside you: FIX (`packages/plugin/core`, `packages/ui`; disjoint).
Never stage or commit on the main checkout.

**Why**: [gate-1.md](../gate-1.md), answered "As recommended" (the dated line in [plan.md](../plan.md), Re-plan). The
API's high-level shape freezes with these applied.

**Read first**: gate-1.md whole; the designs it names (`session.md`, `plugin-context.md`, `commands.md`,
`composition.md`, `extensions.md`, `views.md`, `reporting.md`, `security.md`) in `.scaffolds/struct/design/`; the code
mocks `packages/struct/storybook/src/_stories/design/code/{api,examples}`; `@molstar/ui`'s real command types
(`packages/ui/src/commands/types.ts`, `manager.ts`) and its spec (`packages/ui/src/commands/_spec/README.md`);
[measurements.md](../measurements.md); the drift note `command-group` (deleted at FINALIZE; its outcome in commands.md, Running from a host).

**Items**, a commit at each:

1. **G1-1, G1-2, G1-4**: the budgets with their fallback triggers in the designs' performance lines (plugin-context.md,
   session.md as they cite them); the history bounds confirmed; plugin-context.md's Tension on unused managers closed
   with the numbers.
2. **G1-3**: session.md: raw data as archive assets; `PD.ValueRef` as `{ref}` re-bound on open; inputs that are not
   serializable by `config.session.unsavedInputs` (`'asset'` default, `'placeholder'`) with its Configuration row and
   Defaults; "a session round-trips by value, not bytes".
3. **G1-5, G1-6** (designed now, built in slice-1): commands.md and plugin-context.md: `group(label, fn, hooks)` on ui's
   manager (runs inside pass its lane, checkpoint hooks `begin`/`commit`/`rollback`, one outcome; any other nested lane
   run refused); `run` returns ui's `RunOutcome<R>`, `changed` an optional field of ui's `CommandResult`;
   `CommandRunOptions` gains `origin`, `gesture`, `onProgress`, passed as `run`'s fourth argument; `confirm` a
   command's own step. The code mock: `StructCommandManager`, `StructRunOptions`, `StructResult` follow (the
   `@ts-expect-error` probe kept). Mark the ui additions as slice-1's in packages.md's `@molstar/ui` table. Close the
   drift note (its outcome line).
4. **G1-7, G1-8, G1-9**: `viewerSpec.toolbar`, `cards`, `tabs` become lists of ids (which show, in what order) over the
   one `places` list; `scene-row` renamed `scene-other-row`; the six added places accepted (their extensions.md rows
   marked "drafted, amended when slice-2 builds it"). composition.md, extensions.md, views.md, features.md,
   `api/viewer.ts`, `api/extensions.ts`, the examples.

**How**: a rewrite keeps its identifiers (EC-, F- ids and spec sections: list them before and after, equal); never cite
designs by section number in code comments (the scaffold's checks); configurable when in doubt; terse, a rule and its
reason.

**Checks**: `npx tsc -p packages/struct/storybook/tsconfig.json`; `npx biome check` and `npx prettier --check` on what
you changed; then `git add` your paths and run `node .scaffolds/_method/_checks/links.ts` and, with `--instance
.scaffolds/struct`, `designs-in-specs.ts`, `no-design-citations.ts`, `defaults-designed.ts`, `file-size.ts`,
`closed-work.ts`.

**Report** (under 400 words): commits; each item with its files; the identifiers kept; anything an answer did not
settle, as a question; the checks' lines.
