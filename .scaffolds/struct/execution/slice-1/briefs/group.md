# Lane GROUP: `group` and `run`'s additions on `@molstar/ui`'s command manager

**Model**: strong (a public API of `@molstar/ui`, the concurrency every Struct\* command runs under). **Base**:
`struct-viewer` (`git reset --hard struct-viewer` first, then `git log --oneline -1` shows the head commit your launch
names, or a later one; stop otherwise). Branch `struct/group`. Beside you: ENGINE, SIZES (disjoint files).

**Why**: slice-1's first lane ([plan](../plan.md), Stage A; GATE 1, G1-5 and G1-6 in
[gate-1.md](../../slice-0/gate-1.md)). CORE's runner, presets and loaders compose commands through `group`; a host
reads `changed` and `detail` codes ([commands.md](../../../design/commands.md), Running from a host or a test; Results and
errors). Generic: no structure in it ([packages.md](../../../design/packages.md), What `@molstar/ui` gains, the slice-1
rows).

**Read first**: commands.md (Effects; Results and errors; Running from a host or a test; History; Consequences 5);
[plugin-context.md](../../../design/plugin-context.md) (Commands and undo: "A group is one checkpoint", "What a run
returns and knows"); [reporting.md](../../../design/reporting.md) (Tasks, progress and cancellation); packages.md's
three slice-1 rows; `packages/ui/src/commands/_spec/README.md` §2, §4.6, §4.7; `manager.ts`, `run-queue.ts`,
`types.ts`, `validate.ts` and `_test/run.test.ts`; the code mock `code/api/commands.ts` (`StructCommandManager`,
`StructRunOptions`, `CommandGroupHooks`); the plan's Gate 0 answers 1–4.

**Items**, a commit at each:

1. **`group(label, fn({ signal, run }), hooks?, options?)`**: takes the lane as one `commit` run titled `label`; the
   bound `run` passes the group's lane inline, takes the group's signal and `options.origin` unless given its own;
   `hooks.begin` before `fn`, `commit` when `fn` resolves and every inner run succeeded, `rollback` otherwise; the
   first failing inner run aborts the group's signal and is the group's result; one outcome on `outcomes`, none for
   inner runs; a group inside a group joins the outer one; default hooks from the manager's constructor (Gate 0, 1).
   Proof: `_test/group.test.ts`, a test per rule, titled by it.
2. **Joining a running lane run**: `group` given a running lane run's signal joins that run instead of taking the lane
   (a preset composing others). Proof: "a group with a lane run's signal joins it", "a group joined twice is one step".
3. **The nested-run rule kept**: any other `commit` or `output` run from inside a lane run that is not a group is
   `blocked` ("X cannot run inside Y"), at once; `view`, `transient`, `read` run beside. Proof: the existing tests
   still green, one added for a run inside a group's inner run.
4. **`CommandRunOptions`**: `origin?: string`, `gesture?: string`, `onProgress?(p)`; the options passed to a command as
   `run(args, ctx, signal, options)`; `CommandRun.progress` updated in `runs` (Gate 0, 2). Proof: tests "a command reads
   its origin", "progress reaches the caller and `runs`".
5. **`CommandResult.changed?: boolean`**; a group's is true when any inner run's was (Gate 0, 3). Proof: a test.
6. **`when` and `check` may return `{ message, code, data? }`**, carried as the outcome's `detail` on `blocked` (`when`)
   and `invalid` (`check`); the menu greys and explains with `message`; `describe` returns it as `reason` and `detail`
   (Gate 0, 3). Proof: tests on `run`, `describe` and the invocation.
7. **`checkArgs` for `mapped`, `conditioned`, colors, vectors and lists** (Gate 0, 4; EC-246 in a title). Proof: tests
   in `_test/run.test.ts`.
8. **Spec and changelog**: ui `commands/_spec` §2 (the fourth argument, `when`'s object), §4.6 (the options, `changed`,
   `detail`, `group`: its "Not here: `group`" line replaced), §4.7 (groups in the lane); the
   `.v6/changelogs/ui-struct-slice-1.md` text and any `breaking-v6-changes.md` line in your report. Proof: the sections.

**How**:
- **host neutral**: ui has no history; the checkpoint is the host's hooks. Never take the host's keymap or undo stack.
- **two consumers**: a menu run, a host `run` and a `group` against one queue, live in one test.
- **every consumer checked**: grep for `CommandManager`, `when(`, `check(`, `.run(` users (Prism, the apps, Seq\*'s
  viewer, the plugin UI); each keeps its behavior or is listed in the report.
- **minimal code**: `manager.ts` is 664 lines; `group` goes in its own module beside `run-queue.ts`; past 800 lines a
  question (§module-size).
- **its performance representative**: `packages/ui/src/commands` quick under 2 s; `node packages/ui/_measure/sizes.mjs`
  (SIZES's, merged first) within +2 kB of the base.
- **probes**: a `@ts-expect-error` on `group`'s bound `run` with a wrong signature, and on `when` returning a bare object
  without `message`.

**Where**: a worktree on `struct/group`. Touches `packages/ui/src/commands/` only. Out of scope: the menu's views
(slice-2's MENU), the params form. Headers: the root `AGENTS.md` rule. Hot files never touched: `package.json`s, the
lockfile, `.v6/`, the work folder, the code mocks (an amendment goes in your report). A name past packages.md's slice-1
rows stops the lane. Write only in your worktree and your own temporary space. Never touch the network.

**Checks**, each its own command, green only on exit 0 with a non-zero test count: `pnpm test:unit packages/ui` three
times, one with `--sequence.shuffle`; `npx tsc -b`; `npx tsc -p packages/struct/storybook/tsconfig.json`; `pnpm lint`;
`pnpm format:check`; `pnpm check:workspace`. Already red at the base: name it, don't fix it.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused (report the action
and why; don't work around it).

**Report** (under 600 words): commits; each item with its proof; each check with its exit code and test count;
assertions deleted, skipped or weakened, and every changed expectation with why; every consumer whose behavior changed;
the size before and after; the changelog text and any breaking line; the code mock amendments needed; drift, gaps and
followups.
