# Lane FIX: what the lanes left

**Size**: normal. **Base**: the head the orchestrator gives (SHELL2 merged), on `upstream/fix`.

**Goal**: the open faults of `findings.md` marked FIX are gone.

**Items**, a commit each, red test first:

1. **The measure bar by keys**: an arrow key in its modes keeps the focus on the mode chosen; `ToolChip` is not built again as its
   tool's mode changes. The words alone are still what a reader hears.
2. **A volume alone**: opening one never says "No structure is loaded."; the volume is framed. A structure's framing is as before.
3. **An icon's weight**: a page with a `Button` and its own icons does not load the whole icon set (22 kB), while an icon by name
   still works everywhere it does now, on the first frame in both apps. Proof: `examples/ui-react`'s bundle, the size bounds
   lowered to what is won. If a name cannot be had without the set, say what it would cost the callers and leave it.
4. **Right to left, docking `over`**: the free rectangle is on the side the docked columns are.
5. **The strip's hairline**: Struct\*'s sequence strip with a pane docked at its right shows no stub of a line.

**Files**: `packages/ui/core/src/{stage,components/{icon,button},shell}/`, Struct\*'s `features/camera` and strip.
Not: `components/popover`, `packages/seq` (SEQDOM has them).
**Checks**: touched tests; `check edit` for ui and struct; by script in Chrome: 1, 2, 4, 5; pictures of what changed.
**Rules**: the loop, Always. **Report**, under 200 words: items with proof, weights, differing pictures, the changelog text.
