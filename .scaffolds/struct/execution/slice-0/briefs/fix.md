# Lane FIX: GATE 1's fix point (G1-10)

**Model**: fast (three small fixes, each with a test). **Base**: `struct-viewer` at the orchestrator's head (`git reset
--hard struct-viewer` first). Branch `struct/fix`. Beside you: GATE1-APPLY (the designs and the code mocks; disjoint
files). Never stage or commit on the main checkout.

**Why**: [gate-1.md](../gate-1.md) G1-10, answered "As recommended". No design needed.

**Items**, a commit at each:

1. **The engine's uncalled default.** `packages/plugin/core/src/state/transforms/structure/selection.ts:50` and `:99`:
   `PD.Value<Expression>(MolScriptBuilder.struct.generator.all)` (and `.empty`) pass the builder function, not an
   expression; a saved session carries a function. Call them (check every other `PD.Value<Expression>` default in
   `packages/plugin/core/src/state/transforms/` for the same mistake). Proof: a quick test that the transformers'
   default params are JSON-serializable and equal after `JSON.parse(JSON.stringify(...))`.
2. **A dismiss layer whose element is gone still claims keys.** `packages/ui/src/components/popover/dismiss.ts`: a
   layer left open (its element removed without its close) keeps its capture-phase `keydown` listener and takes the
   next Escape. A layer whose element is no longer connected releases itself and passes the key on. Proof: a quick
   test (a menu's element removed, then an Escape reaches the next handler); the context-menu test's repeat loop
   (UI-FLAKE, `9d1faa42f`) may then go back to one Escape a menu: keep whichever is right, say which.
3. **region-view's axe test under load.** `packages/ui/src/shell/_test/region-view.test.tsx` "is accessible (axe):
   panes, a stage without a header, a panel" fails on `aria-tooltip-name` in some full runs under load (never alone).
   Suspected: the shell's tooltip (`components/tooltip/tooltip.ts`, a show timer) revealed during a slow `axe.run`. Find
   the cause (fake timers, or a slowed axe run, to reproduce), fix the code if a tip can show empty, else the test.
   Proof: the reproduction before, green after; 10 full `pnpm test:unit packages/ui` runs green.

**How**: the repository's `AGENTS.md` (headers: `@author David Sehnal <david.sehnal@gmail.com>`, 2026; tests in
`_test/`, quick lane); reuse before writing helpers. A `.v6/changelogs/` line is the orchestrator's: put its text in the
report if a fix is user-facing.

**Checks**: `pnpm test:unit packages/ui packages/plugin/core`; `npx tsc -b`; `pnpm lint`.

**Report** (under 300 words): commits; each item's cause, fix and proof; any changelog line.
