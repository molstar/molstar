# Lane SESS: the session, the v5 translator, snapshots

**Model**: strong (a file format and a translator on untrusted input). **Base**: `struct-viewer` (`git reset --hard
struct-viewer` first, then `git log --oneline -1` shows the head commit your launch names, or a later one; stop
otherwise). Branch `struct/sess`. Beside you: LOOK, SEL.

**Why**: stage B, wave 3 ([plan](../plan.md)); [session.md](../../../design/session.md), [markdown.md](../../../design/markdown.md)
(the model). Rows F-SESS-1…10, F-SNAP-1…9, plugin part ([slicing.md](../../foundations/slicing.md), slice-1). DATA
loads MolViewSpec onto your snapshots after you merge.

**Read first**: session.md whole (the data level; non-JSON params from GATE 1, G1-3: raw data as archive assets,
`PD.ValueRef` as `{ref}`, `config.session.unsavedInputs`; "a session round-trips by value"); markdown.md (one dialect,
every link runs a command); [plugin-context.md](../../../design/plugin-context.md) (Guardrail 5: the snapshot manager,
provisional); [security.md](../../../design/security.md) (What an opened file may cause); [packages.md](../../../design/packages.md)
(What `@molstar/core/repr` gains, if needed); slice-0's [measurements.md](../../slice-0/measurements.md) (Save then open);
the spike's `ref-id.ts`, `params.ts`; the code mocks `code/api/session.ts`, `code/examples/session.ts`.

**Items**, a commit at each:

1. **The session tree** on `@molstar/core/repr`: one language assembled from the composition's registry; the ref ↔ id
   map (the spike's bijection, its test). Proof: `session/_test/language.test.ts`, `ref-id.test.ts`.
2. **Save, open, clear, partial open**; archives with assets and held files; JSON and MessagePack; open is one undo
   step. Proof: tests; a session saved by the default spec opened by the minimal and saved again equal by value
   (composition.md, Consequences; EC-141).
3. **Save then open over every built-in transformer's params** (the spike's `params.ts` as a conformance test).
   Proof: `session/_test/params-roundtrip.test.ts`.
4. **The v5 translator** on fixture sessions; unknown kinds as placeholders with warnings. Proof: tests, codes
   `struct.session.v5.*`.
5. **Snapshots**: the list over the engine's manager (Guardrail 5), playback, transitions, the descriptions' link table
   and the `link` origin (only `safe` commands run). Proof: tests.
6. **Performance**: open of 2,000 cells and 20 steps ≤ 2 s, save and translate at that size (heavy); the security bounds
   on the largest fixture sessions (medium). Proof: the plan's Measurements commands.
7. **Spec sections**: session's and markdown's plugin rows. Proof: the sections.

**How**: host neutral (files and assets are ports); a `repr` addition (a language built at run time, ids unique across a
level) lands with its section in core's `repr` spec, or stops the lane if past packages.md's two items; probes for
typed commands; every number a configuration item.

**Where**: a worktree on `struct/sess`. Touches `src/session/`, `src/features/snapshots/`, and
`packages/core/src/repr/` only for packages.md's two items. Hot files never touched; `spec.ts`, `bridge.ts` lines in
your report. Fixtures from the repository; never the network.

**Checks**: `pnpm test:unit packages/struct/plugin packages/core/src/repr`; `pnpm test:medium packages/struct/plugin`;
`pnpm test:heavy packages/struct/plugin/src/session`; `npx tsc -b`; `pnpm lint`; `pnpm format:check`;
`node packages/struct/_measure/sizes.mjs`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused.

**Report** (under 500 words): commits; each item with its proof; checks; numbers; the hot-file lines; drift and
followups.
