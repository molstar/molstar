# State: slice-10   (updated 2026-12-18, by the lane)

Branch: `lane/batch1-ui`

## Where it stands

Built: N48–N57, each with a quick test shown failing without its fix; N58 moved out (the plan: a design first).

## Findings

- Two tooltip layers (the shell's, its root's) wrote the hidden tip on every key: a tree's focus test counts writes
  before a frame. Fixed in the layer: a hidden tip is not written again.
- A pill refitting by a `watch` on its words counted a render of the line in an inspector's render budget: it listens
  instead.
- `npx tsc -b` reported errors in files not changed until the core and ui projects were built with `--force`: a stale
  build in the worktree, not the code.

## Next

The orchestrator's merge; the look of the rail press, the tips, the pill and the over view of a size by eye in the
stories.

## Blockers and open questions

None.

## Verify

`pnpm test:unit packages/ui`; the instance's checks (`../../AGENTS.md`, Checks).
