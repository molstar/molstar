# State: slice-27

Branch: `graphics/slice-27`, from `5f99b8120`

## Where it stands

Every item is in, reviewed twice ([findings.md](findings.md)), and in a pull request (`faster-graphics-tests`). The [fold-back](foldback.md)'s two
rules are in the principles, the second review's fixes in the code. The raster tests ask whether it drew. The WebGPU
tests run without a GPU by `--software`, and count nothing that other files left.

What it found and leaves is in `packages/graphics/TODO.md`: a plugin on a shared context leaves the surfaces it still
shows; six tests that fail on Windows' software renderer.

## Next

Nothing. The [fold-back](foldback.md)'s two rules are merged; no plan is drafted: the author picks.

## Verify

`node scripts/native.mjs test webgpu <files>`, `node scripts/native.mjs test webgpu-heavy`, `pnpm test:unit`,
`pnpm test:medium`; the instance's checks ([AGENTS.md](../../AGENTS.md)).

Closed: records/slice-27/faster-tests.md
