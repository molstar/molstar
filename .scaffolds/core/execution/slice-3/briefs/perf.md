# Lane PERF: CBOR's per-column cost back within budget

**Model**: strong. **Base**: `claude/core-repr-needs-2-694a35` at the orchestrator's head (`git reset --hard
claude/core-repr-needs-2-694a35` first). Branch `core/perf` in `.claude/worktrees/core-perf`. SPECREAD runs beside
you (spec files only, light tests): measure when `uptime`'s 1-minute load is under 3, interleaved, best of 15.

**Why**: slice-3's measurements: CBOR decode of a 10^5-node tree with small columns at every node (2×10^5 small
`Int32Array` and category columns) is +2.2 to +4.6 % (min) against the parent a2a99c6ee, over the plan's 3 % read
budget; the atom-only tree is −0.1 %, so the cost is per column (alignment padding read, `canonicalView`, a
`Canonical` WeakSet add per column, `categoryFromCodes`' canonical scan — a guess, not profiled). MessagePack on the
same tree is −4 to −6 %.

**Read first**: the measurement scripts `/private/tmp/claude-501/s/700519726221/scratchpad/measure/ab.mjs` and
`drive.sh` (the node-heavy workload; the parent's built lib in
`.claude/worktrees/core-parent`); `repr/codecs/cbor/cbor.ts`, `repr/tree/column.ts` (`canonicalView`,
`categoryFromCodes`, `Canonical`), `data/cbor/decode.ts`, `data/cbor/typed-arrays.ts`.

**Items**: profile the node-heavy CBOR decode on HEAD vs the parent (`node --cpu-prof`); remove what the profile
names without changing a rule (e.g. no `Canonical` mark or scan for an integer column, which has no NaN; the padding's
nested tags dropped in the fast path; a small column's view vs copy). Target: within 2 % of the parent (min and
median, three rounds), the float, int32 and category rows not worse than HEAD's (float64/float32 0.53 ms, int32 0.01,
category 1.0 per 10^6). Every existing test green; identity unchanged (the hash and equality tests). Proof: the A/B
table before and after.

**Where**: the worktree on `core/perf`; `packages/core/src/repr/codecs/cbor/**`, `repr/tree/column.ts`,
`data/cbor/**`. Out of scope: the spec (SPECREAD's), the work folder, `.v6/changelogs/`, `TODO.md`. Headers as the
root AGENTS.md. Never touch the network; never `git stash`; logs `perf-*` in your own space.

**Checks**: `npx tsc -b --force` at the start; `pnpm test:unit packages/core`, `pnpm test:unit`, `pnpm test:medium`,
`npx tsc -b`, `pnpm lint`, `pnpm format:check`, `pnpm check:workspace`, `pnpm test:heavy packages/core/src/repr`
alone.

**Commit as you go** (`git commit -- <paths>`), messages ending with
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`. **Stop when** within the target, or the profile shows the
remaining cost is the alignment rule itself (say so with numbers). **Report** (under 400 words): commits; the profile's
named costs; the A/B table; checks.
