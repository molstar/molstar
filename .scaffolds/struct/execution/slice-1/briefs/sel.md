# Lane SEL: the selection, the target reader, focus, named selections, measurements

**Model**: strong (the one addressing type every command reads). **Base**: `struct-viewer` (`git reset --hard
struct-viewer` first, then `git log --oneline -1` shows the head commit your launch names, or a later one; stop
otherwise). Branch `struct/sel`. Beside you: SESS, LOOK.

**Why**: stage B, wave 3 ([plan](../plan.md)); [selection.md](../../../design/selection.md). Split from the slicing plan's
SEL (Gate 0, 9): hover, marks and events are HOVER's. Rows F-SEL-\*, F-FOCUS-\*, F-MEAS-\*, plugin part.

**Read first**: selection.md whole; [commands.md](../../../design/commands.md) (Targets; Results and errors:
`struct.target.ambiguous`); the shared principles' `queries` module (`.scaffolds/principles/`, from slice-0's QUERIES);
`packages/query-language`; the code mocks `code/api/target.ts`, `code/examples/selection.ts`.

**Items**, a commit at each:

1. **`Target` and the target reader**: keywords, addresses, node refs, MolScript and PyMOL queries (on `queries`),
   resolution per current structure, a broken query explained with its position, `config.targets.ambiguous`. Proof:
   `selection/_test/target.test.ts` (EC-5 in a title).
2. **The live selection**: modes, picking level, extend, toggle, the bounded history (`selection.previous`, `restore`),
   a `view` effect. Proof: tests.
3. **Named selections** (`commit`), **focus** and its history. Proof: tests.
4. **Components from targets**; **measurements** (F-MEAS-\*). Proof: tests.
5. **Performance**: keyword resolution on 1,000,000 atoms under a frame; toggles independent of the selection's size
   (heavy). Proof: the plan's Measurements command.
6. **Spec sections**: selection's plugin rows. Proof: the sections.

**How**: host neutral; reuse `@molstar/core`'s `OrderedSet`, `SortedArray` before helpers; probes for typed commands;
every number a configuration item.

**Where**: a worktree on `struct/sel`. Touches `src/selection/`, `src/features/{selection,focus,measurement}/`. Hot
files never touched; `spec.ts`, `bridge.ts` lines in your report. Never touch the network.

**Checks**: `pnpm test:unit packages/struct/plugin`; `pnpm test:heavy packages/struct/plugin/src/selection`;
`npx tsc -b`; `pnpm lint`; `pnpm format:check`; `node packages/struct/_measure/sizes.mjs`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused.

**Report** (under 500 words): commits; each item with its proof; checks; numbers; the hot-file lines; drift and
followups.
