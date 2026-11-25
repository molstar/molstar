# Lane FIX: a fix point's open items

**Model**: fast (a closed list, each with its test). **Base**: `struct-viewer` at the orchestrator's head (`git reset
--hard struct-viewer` first, then `git log --oneline -1` shows the commit the launch names or later; stop otherwise).
Branch `struct/fix-<stage>` (`struct/fix-a` after stage A). Beside you: the code-mock lane (disjoint files). Never stage
or commit on the main checkout.

**Why**: the plan's fix points: `fixes.md`'s open items, small findings that need no design.

**Items**: every item under `## Open` in [fixes.md](../fixes.md), each a commit, each done as its "Done when" says. A
test red by order is fixed in its file (the root `AGENTS.md`, Tests: a file restores the module state it changes), never
by isolating it. A look item (the tooltip hand-off) also updates its package's `_spec` and is checked in a visible
Storybook pane (`http://localhost:6007`, light and dark): describe what you saw.

**How**: the root `AGENTS.md` (headers, tests in `_test/`, quick lane); reuse before writing helpers. You touch
module-level state: run each touched package's quick lane three times, one with `--sequence.shuffle`, and every
order item under its seed and three more.

**Checks**: `pnpm test:unit` for each touched package; `npx tsc -b`; `pnpm lint`; `pnpm format:check`; `pnpm -C
packages/ui styles:check` if a style changed; `node packages/ui/_measure/sizes.mjs`.

**Report** (under 350 words): commits; each item's cause, fix and proof; anything not fixed and why; hot-file lines;
the changelog line for user-facing fixes (the tooltip hand-off, the refusal's `field`).
