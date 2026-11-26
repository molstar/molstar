# Fixes: slice-2's small findings

Slice-1's three carried items (`../slice-1/fixes.md`, Open) fixed here, below.

## Open

(none)

## Fixed

FIX stage A (`28f25d29f`):

- **1CBS draws as sticks, not the default look** (the orchestrator's look at SHELL's merge, 2026-11-26,
  `Struct*/Viewer/Viewer/Default`; reproduced in the pane; cause found by SHELL). The plugin's `auto` preset
  (`packages/struct/plugin/src/features/look/presets.ts` ~249) inverts the engine's medium-size branch: the engine
  picks polymer-and-ligand when residues ÷ gaps > 3 (infinite with no gaps); the port only when
  `polymerGaps > 0 && residues/gaps < gapRatio`, so 1CBS (137 residues, no gaps) falls to atomic detail. Kind: bug
  (blocks Gate 3's core tasks). Done when: a test that 1CBS's auto preset is polymer-and-ligand, and the gap rule
  matches the engine's on both sides of the ratio.
- **Settle in a page that draws no frames** (slice-1's carried): a paused clock settles without a frame,
  `struct.plugin.clock-paused` once until a settle sees the clock running.
- **MolViewSpec stories at phone width** (slice-1's carried): the panel stacks under the canvas below 600 px.
- **`check:workspace`'s export check in a fresh worktree** (slice-1's carried): reads sources where `lib/` is unbuilt;
  `registry-compare` and `composition-check` still read built `lib/` (the TODO).
