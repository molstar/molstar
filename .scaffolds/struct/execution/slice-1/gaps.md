# Gaps: slice-1

Decisions made without the author (Running while the author is away) and questions for the next gate, each with
its recommendation. The author answers "as recommended, except …".

- **G-1 Tiled vs untiled compared by a tolerance** (CANVAS, 2026-11-25). On real hardware (Dawn, Metal) each tile's
  own projection draws object edges a pixel apart: 0–10 pixels differ on most cases, 163–178 on the gradients, never
  in a seam line. The test's "within one level a channel" became at most 0.1 % of pixels and 16 on any row or column.
  **Recommended**: accept (an edge, not a seam); the tolerance stays in the test's comment.
- **G-2 A tiled image drops an effect it cannot overlap** (CANVAS). At default zoom with targets capped at 4,096 the
  default occlusion (32 Å) reaches past a tile's overlap, so a tiled 8,192² export turns occlusion off with a warning;
  untiled images keep it. **Recommended**: accept for slice-1; slice-2 lifts it (a larger overlap or occlusion
  computed once over the frame), in `packages/struct/TODO.md`.
- **G-3 The minimal bound raised to +140 kB** (wave 4: HOVER's events and bindings in core, MolViewSpec's shared code,
  Export in the minimal spec), the sizes rule. **Recommended**: noted; measured +137.4 kB.
- **G-4 Headless screenshots draw no scale line** (ADAPTER's merge, the orchestrator). The Storybook's type check reached
  `packages/plugin/headless/src/screenshot.ts` for the first time: its default camera helper set `axes` off but not
  v6's `scale` line, which its type requires; `scale: off` added (a screenshot draws no gizmos). Before, the runtime
  kept the scale line's default (on). **Recommended**: accept.
- **G-5 The Storybook's real-plugin drift** (ADAPTER): the plugin has no DOM canvas host (the Storybook has its own
  until slice-2's viewer), no `models.audio`, snapshot steps do not drive the camera, markdown `!command` links are
  text; the plugin's policy does not refuse `fixture:../x` (the Storybook's asset manager does). **Recommended**: the
  camera on steps and the markdown links in stage B's FIX if small, the rest slice-2.
- **G-7 A task's cancel finds its run by state, not by signal** (CMD). ui's `CommandRun` exposes no signal, so a task
  claims the one unclaimed running run of its command (exact while one lane run runs at a time). **Recommended**: a
  `signal` on ui's `CommandRun` in slice-2 (a small `@molstar/ui` API addition), then a lookup.
