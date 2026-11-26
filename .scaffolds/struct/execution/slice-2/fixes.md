# Fixes: slice-2's small findings

Carried from slice-1 (`../slice-1/fixes.md`, Open): settle with no frames (a hidden pane); MolViewSpec stories at phone
width; `check:workspace` on unbuilt `lib/*.css` in a fresh worktree.

## Open

- **1CBS draws as sticks, not the default look** (the orchestrator's look at SHELL's merge, 2026-11-26,
  `Struct*/Viewer/Viewer/Default`; reproduced in the pane; cause found by SHELL). The plugin's `auto` preset
  (`packages/struct/plugin/src/features/look/presets.ts` ~249) inverts the engine's medium-size branch: the engine
  picks polymer-and-ligand when residues ÷ gaps > 3 (infinite with no gaps); the port only when
  `polymerGaps > 0 && residues/gaps < gapRatio`, so 1CBS (137 residues, no gaps) falls to atomic detail. Kind: bug
  (blocks Gate 3's core tasks). Done when: a test that 1CBS's auto preset is polymer-and-ligand, and the gap rule
  matches the engine's on both sides of the ratio.

## Fixed
