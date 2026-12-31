---
title: Tests
description: 'The test lanes of the Mol* v6 repository: quick, medium and heavy, and the native backends.'
---

Tests are run by [Vitest](https://vitest.dev) and live in `_test/` folders next to the code. They never reach the
network. A test is in one of three lanes:

| Lane   | What                                                                                 | Command            |
| ------ | ------------------------------------------------------------------------------------ | ------------------ |
| quick  | deterministic, small fixtures, well under a second a test                            | `pnpm test:unit`   |
| medium | tagged `medium`: a second or more, large fixtures, whole sweeps, the native GL suite | `pnpm test:medium` |
| heavy  | tagged `heavy`: wall-clock bounds, scaling, full-size fuzzing, CLIs, Chrome          | `pnpm test:heavy`  |

CI runs the quick and medium lanes on every push; the heavy lane runs nightly. `pnpm test:unit packages/ui/core` runs
one folder; `pnpm test:watch` runs in watch mode.

The native backends (`gl`, `canvas`, `webgpu`) are not installed by `pnpm install`. Install them into an ignored cache
when you need them:

```sh
pnpm native:install                # gl
pnpm native:install -- --canvas    # gl and canvas, for mvs-render
pnpm native:install -- --webgpu    # gl and webgpu
pnpm test:native                   # the quick and medium lanes with the native backend
pnpm test:native -- webgpu         # the headless WebGPU tests; with --software without a GPU, as on CI (Windows)
pnpm native:run -- node cli/mvs-render/lib/mvs-render.js --help
```
