# Lane GATE2: the fixes GATE 2's read asks for

**Model**: strong. **Base**: `claude/core-repr-needs-2-694a35` at the orchestrator's head (`git reset --hard
claude/core-repr-needs-2-694a35` first; `git log --oneline -1` shows the commit adding this brief or later). Branch
`core/gate2` in `.claude/worktrees/core-gate2`. Nothing beside you.

**Why**: slice-3, GATE 2: the spec read against [child-places](../../../design/child-places.md) P1–P4 and R18 by a
fresh agent; its fixes are a lane of their own, reviewed as any lane.

**Read first**: child-places' Decision (revised at 4ecb21ea9); `repr`'s spec `patches.md`, `merge.md`,
`definitions.md` › The surface, `README.md` › The tree, Configuration, Tests.

**Items**, a commit at each:

1. **code: an id-less node takes an index place wherever it goes** (child-places P1, "An id-less node takes an index
   place"): a `move` of an id-less child (by `child`) into a parent of id'd children only with `after` or `last` is
   accepted today (`work.ts` move; `override-run.ts` ~296), where its insert is refused `repr.patch.id`
   (`work.ts` ~513-516). Refuse it alike in the patch work and the override run. Proof: patch conformance refusals
   (both places) and a dry-run test, failing without the fix.
2. **spec: the surface** (definitions.md › The surface, "A `set` on the surface", ~20-23): `.` takes `set`, `unset`,
   `remark`, and a `remove` or `move` with `child` (`.` then a parent). Move the two surface rules for index ops stated
   only in patches.md ~81-85 ("with `child`, `.` may hold children"; "a child with an id taken by index judged on the
   surface as by its address") into definitions.md › The surface; patches.md keeps a pointer (file, section, lead).
3. **spec: one statement each**: an insert by index taking an operator form is stated in README.md ~74-78 and
   patches.md ~52: keep it once (in the area's file, patches.md), the other pointing to it.
4. **spec: Configuration**: README.md › Configuration gains a row for `diff`'s bound (10^6 steps of the walk under one
   parent, internal, no option, as the printing's width row reads); patches.md points to it.
5. **spec: Tests**: README.md › Tests names the child-places coverage per lane: quick (id-less children in diff's and
   merge's seeded laws, the conformance cases), medium (the sweeps of `places-merge`, `places-diff`,
   `places-property`), heavy (`places-scale.test.ts`'s rows).
6. **spec: no origin names**: patches.md ~314 "Myers' O((n+m)·D) greedy walk" → "a greedy O((n+m)·D) walk along
   diagonals" (code comments may keep the name).

**Where**: the worktree on `core/gate2`; `packages/core/src/repr/**` and its `_spec/`. Out of scope: everything else,
the work folder, `.v6/changelogs/`, `package.json`, the lockfile, `TODO.md`. Headers: every file you modify gets
`@author David Sehnal <david.sehnal@gmail.com>` if not already there and its copyright years extended to 2026. Never
touch the network; never `git stash`; logs in your own space, files `gate2-*`.

**Checks** from the worktree root, green only on exit 0 with a non-zero count; `npx tsc -b --force` once at the start:
`pnpm test:unit packages/core`, `pnpm test:unit`, `pnpm test:medium`, `npx tsc -b`,
`node scripts/workspace/assets.mjs`, `pnpm lint`, `pnpm format:check`, `pnpm check:workspace`,
`node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/core`,
`node .scaffolds/_method/_checks/no-design-citations.ts --instance .scaffolds/core`. Green at the base (quick 19,259,
medium 1,101, `repr` heavy 51).

**Commit as you go** (`git commit -- <paths>`), messages ending with
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`. **Stop when** green, or a check failed twice after a fix,
or a step is refused.

**Report** (under 500 words): commits; each item's proof; checks with exit codes and counts.
