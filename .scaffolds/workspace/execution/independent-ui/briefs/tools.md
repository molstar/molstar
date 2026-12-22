# Lane TOOLS: a line of items, tools on the canvas, the corners

**Size**: normal. **Base**: the head the orchestrator gives (SHELL merged), on `upstream/tools`, in a worktree of its own.

**Goal**: what lies over a canvas yields in one order, takes a press in one way and shares its corners in one way.

**Read first**: `independent.md`, "A line of items"; `reports/ui-a` decision 6 and section 2; `findings.md`, faults named TOOLS.

**Items**, a commit each, red test first:

1. **One line of items**: a list, each with its forms (full, icon, in the menu) and priority; the pure fit stays, the five
   fixed segments go. Items are actions.
2. **`stageTools`** with the pen's pressure; Struct\*'s draw layer for a clip uses it; Space gives the press to the camera.
3. **`CornerStack`** in Struct\*, its own "N more" goes; its order in the bottom corner kept.
4. The selection bar and the scale bar never cover each other.

**Files**: `packages/ui/core/src/stage/`, `components/`; Struct\*'s stage, overlays, clip layer.
**Checks**: touched tests; `check edit` for ui and struct; by script: a clip drawn by mouse and touch, Space in mid-tool, Escape;
pictures. **Rules**: the loop, Always.
**Report**, under 300 words: items with proof, lines gone, differing pictures, the changelog text.
