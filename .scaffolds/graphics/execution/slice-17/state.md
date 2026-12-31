# State: slice-17

Branch: `claude/ssgi-code-review-3ff763`, not published

## Where it stands

Every item of the [checklist](checklist.md) is done, the failures that the independent review found, here and in
`slice-18`, among them; what each found is in [findings.md](findings.md), what the work taught in
[foldback.md](foldback.md). The rules the code follows are `packages/graphics/_spec/effects.md`'s sections 4 and 5, the
changelog's entries `.changelogs/unreleased/illumination-fixes.md`, the open items those of `packages/graphics/TODO.md`
("Illumination", "Effects", "Surfaces", "Tests"). Nothing has run in CI.

## Next

Nothing planned in this area. Two questions are undecided, in the TODO: ambient occlusion at a canvas's left edge, and
emission that counts twice.

## Verify

- `npx vitest run --root . --mode pr` over `packages/graphics/src/canvas3d` and, in
  `packages/engine/headless/src/_test/`, `webgpu-illumination`, `webgl-illumination`, `webgpu-partial-view`,
  `webgl-partial-view` (each skips without its native module).
- `pnpm test:visual`, the cases of illumination, occlusion, outlines and stereo.
- The instance's checks (`../../AGENTS.md`). On Windows `principles-ids` finds no id and fails, on `master` too: it
  splits paths at `/`.

Closed: records/slice-17/illumination.md
