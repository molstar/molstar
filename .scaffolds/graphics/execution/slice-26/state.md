# State: slice-26

Branch: `claude/sphere-illumination-perf-063f30`, from `eae10529e`

## Where it stands

MARK is in: marking reads the traced input's depth (`packages/graphics/_spec/marking.md`, section 3). INPUT is in: the
raster draws the tracing input (`_spec/sphere-raster.md`, section 4). THICK is in: it draws the thickness too. Their
figures are in [findings.md](findings.md), the plan's budgets met. All three are reviewed, the
fixes too, what held is fixed. Gate 0 is passed, every question as recommended.

QUALITY is in: `TraceQuality` sets the rays and steps, `UnfinishedFrames` has the canvas's loop wait for the GPU
(`_spec/effects.md`, section 4, and `_spec/canvas.md`, section 1). QUARTER is in: where that is too slow, a turn traces
one pixel in four (the same section). Both are reviewed, the fixes too.

LOOK is done: the budgets are met, the largest packs are slow by their thickness ([findings.md](findings.md), "LOOK's
figures").

BACK is in: the thickness culled from behind (`_spec/canvas.md`, section 1), `hiZ.occluderGrid` to turn the density grid
off. Reviewed, what held is fixed.

GRID is in: rays dimmed behind what is in front by the density grid, no thickness drawn where there is one
(`_spec/effects.md`, section 4), `frontThickness` its setting. Reviewed, what held is fixed.

The close: the changelog's entry is `.changelogs/unreleased/illumination-close-to-spheres.md`, the viewer's size budget
is raised by what was added, what is open is in `packages/graphics/TODO.md`.

## Next

Nothing. The [fold-back](foldback.md)'s two rules are merged.

## Verify

`webgpu-illumination.test.ts`, `webgpu-illumination-raster.test.ts`, `webgpu-back-culling.test.ts`,
`webgpu-hidden-light.test.ts`, `webgpu-shared-views.test.ts` and `webgl-illumination.test.ts` in
`packages/engine/headless/src/_test/`, the browser cases `renderer/illumination/**` and `renderer/marking/**`;
the instance's checks ([AGENTS.md](../../AGENTS.md)).

Closed: records/slice-26/close-to-spheres.md
