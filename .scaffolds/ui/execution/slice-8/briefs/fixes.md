# Lane FIXES: task words, compact by the free area, a tip's words

**Model**: fast (three scoped corrections). **Base**: this slice's branch at the orchestrator's head. Branch
`ui/slice-8-fixes`. Nothing beside you in `packages/ui`.

**Why**: slice-8, stage 1; [drafts/corrections.md](../drafts/corrections.md) K1–K3, Gate 0's questions 1–4.

**Read first**: the draft; `status/_spec/README.md` section 2, `status/status-line.tsx`, `status-line.module.css`;
`stage/stage-model.ts`, `stage/stage.tsx`, `shell/free-rect.ts`, `shell/shell-model.ts` (`free`), `stage/_spec/README.md`;
`components/tooltip/tooltip.ts` and its tests; the loop's Seeing it (a browser-tier case).

**Items**, a commit at each:

1. **K1**: the words shrink. Proof: a browser-tier case at a narrow width (the words' box ends at an ellipsis, the label's
   first word whole); the story; status, section 2, amended.
2. **K2**: compact by the free width under a shell. Proof: a quick test (a stage 800 px wide, the free rectangle 400:
   compact); undocked unchanged; every app composing a stage under a shell named in the report.
3. **K3**: parts spaced. Proof: a jsdom test of the tip's words over a label and its words; fails on the parent.

**How**: **a look item**: the shared pattern fixed, never one view; **the narrowest token**: no shared token changed.

**Where**: a worktree on `ui/slice-8-fixes`. Touches the files above and their tests and stories. Hot files never
staged. Never touch the network.

**Checks**: `pnpm test:unit packages/ui`; the browser tier for the status line; the type check, lint, format,
workspace, size and instance checks.

**Commit as you go.** **Stop when** green, or the same check failed twice, or a step is refused.

**Report** (under 300 words): commits; items with proofs; the apps that compose a stage under a shell; the changelog
text; what to look at.
