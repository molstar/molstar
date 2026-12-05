# REVIEW-STRONG: the last review of Struct*

**Model**: strong. **Read-only**: a detached, installed worktree at `.claude/worktrees/review-8` (made by the
orchestrator). No commits; write only in your own temporary space.

**Why**: slice-8's plan; the author: "then we do slice 8 with one more review and final fixes".

**Scope**: `packages/struct/*` (the plugin, its views, the extension host), `apps/struct-viewer`, and what they use in
`@molstar/ui`; the 12 extensions' Struct* parts only where they plug in.

**Read first**: `packages/struct/AGENTS.md`, `packages/struct/*/_spec/`, `packages/struct/TODO.md`,
`.scaffolds/struct/design/edge-cases.md` (Outcome), `.scaffolds/struct/execution/slice-8/plan.md` › Open items; v5's
plugin UI (`packages/plugin/ui`) for fidelity.

**Look for**, ranked by what a user meets:

1. **Correctness**: bugs in state handling (undo, disposal, subscriptions, a load's tree), races, leaks.
2. **v5 fidelity**: a v5 action, param, default or example not reachable in Struct* (the rule: every one reachable).
3. **Specs against code**: a spec line the code no longer follows, a decision with no reason.
4. **Patterns**: a view doing locally what a shared `@molstar/ui` pattern does; fixes outside the architecture
   (features, behaviors, ports, registries).
5. **Dead code and leftovers**: unused exports, stale TODO lines, comments citing removed specs.
6. **The open items**: for each in `plan.md` › Open items (the doubtful edge cases, config read by nothing,
   `context-lost`), say what the code does and propose fix, TODO or drop.

**Confirm by running** where you can: a test, a short script, or the built app (`pnpm -C apps/struct-viewer build`, one
browser tab, closed after; the app's own loads only, no other network). Never `git stash`, never a shell `&`. One wide
test run at most, with `--exclude '**/*particle*/**' --exclude '**/*particle*'`.

**Report** (under 1,200 words): findings ranked (blocker, major, minor, polish), each as `review.md`'s entry line with
`file:line` and how confirmed (ran / read); then the open items' proposals; then what you checked that holds.
