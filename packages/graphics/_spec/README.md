# Mol\* graphics: the specification

`@molstar/graphics` (`packages/graphics/`): the canvas, its passes and effects, and the GL layer under them (WebGL and
WebGPU). This spec is for working on the code without reading all of it: the decisions, each a rule and its reason. Code
comments cite sections (`effects.md §1`). The code is the truth for how. Open items: [../TODO.md](../TODO.md).

| File                     | What it covers                                                        |
| ------------------------ | --------------------------------------------------------------------- |
| [effects.md](effects.md) | the post-processing effects and screen effects: what their params are |
