# Plan: a smaller Struct\* plugin

## Status

- **In progress**, wanted by the maintainer (2026-12-23: "i think it's too big and we should address that"; optional particles, surfaces
  and the like "makes sense"). No target is agreed; 800 to 900 kB was asked about.
- **Steps 1, 2 and 4 are built, 3 as far as the engine and the model go** (branch `claude/struct-plugin-parts`; the canvas's Parts and
  Backends sections of Struct\*'s plugin spec). Gzip, kB:

| | before | parts | backends | particles | `immutable` |
|---|---|---|---|---|---|
| plugin, minimal | 1,375 | 1,265 | 999 | 981 | **963** |
| engine, minimal | 1,092 | 1,092 | 828 | | **794** |

  The minimal keeps antialiasing and multi-sampling (the maintainer, 2026-12-24: "we should keep in minimal spec"): with them it is
  **1,013**. Every feature with lazy parts and backends: 1,129; the default, every part and both backends in the start: 1,509; the Struct\* app's
  start 1,856 → 1,522.
- **What is left needs `@molstar/graphics` changed**, so an agreement with those who work on it (step 3).

## Measured

2026-12-23, the main line at `c2149e220` with the independent UI; what loads before any dynamic import, minified; gzip level 9, brotli
11; kB of 1,000 bytes. "Without" reads the files as empty, so a figure is what can be saved, not a build that runs. Parts overlap: their
savings do not add up.

| Composition | gzip | brotli |
|---|---|---|
| bare engine, minimal | 1,092 | |
| plugin, default | 1,540 | |
| plugin, default, neither optional passes nor effects | 1,430 | |
| plugin, default, WebGL alone | 1,389 | |
| plugin, default, both | 1,276 | |
| **plugin, minimal** | **1,375** | **1,097** |
| without the optional passes | 1,347 | |
| without the optional effects | 1,293 | |
| without both | 1,264 | |
| WebGPU alone | 1,270 | |
| WebGL alone | 1,223 | |
| **lean: neither, WebGL alone** | **1,109** | **904** |
| lean, all that the next table names out | 953 | 778 |
| minimal, without `@molstar/graphics` at all | 597 | 491 |

From the lean one, each alone (gzip):

| Part | Saves | Who brings it |
|---|---|---|
| surfaces made on the GPU, and the shared compute (`gl/compute/`, gaussian, molecular, blob) | 65 | the renderer, the representations |
| particles | 33 | `PluginContext`: their hierarchy manager and registry; the transforms |
| paged and merged culling, the sphere raster | 31 | the renderer |
| volumes, slices, texture meshes | 26 | the renderer's list of kinds, the shaders |
| `immutable` | 19 | core's state tree, the snapshot list, toasts, a custom property |
| labels (text) | 6 | the renderer's list of kinds |

The lean one by package, minified: graphics 1,579, core 511, model 491, struct 357 (its query language in it), engine 300, npm 108,
`@molstar/ui` 92, io 81.

To repeat: `node packages/struct/_measure/sizes.mjs --only plugin-minimal.ts --without '<regular expression>'`.

## The rule: a composition takes a part, or its lazy loader

The maintainer, 2026-12-23: "add "lazy loaders" for features, so they still show in the UI, but load on demand"; "the lazy loaders
themselves should be "opt in" though".

- A composition names each part one of two ways: the part, its code in the start, or its lazy loader. One it names neither way is not
  there. Nothing is lazy unless the composition says so, and no part turns lazy by itself.
- A lazy loader is a small declaration: the part's id, title, icon, settings and defaults, and what says whether it can run. The UI shows
  it as it shows the part; the code loads when it is first turned on, drawn or opened. Loaded, it is the part: same ids, same settings,
  same sessions.
- The two have entries of their own, so a bundle carries only what it names: a loader never imports its part but by `import()`.

In place, by the part's own choice and not the composition's: color and size themes (`features/look/engine-themes.ts`), particles, volumes and MolViewSpec (`lazyChunk`), a command's run
(`lazyRuns`). In place as the rule says: extensions (`LazyStructExtension`). The canvas's effects and passes (step 1). The engine's lists of effects and passes
tell of a change (`canvas3dEffects`, `canvas3dPasses`), so one can join after the canvas is made; the effects' settings are in a file of
their own (`canvas3d/effects/params.ts`), their code is not needed to show them.

What each lazy loader has to answer:

- **Opening**: a session, a link, an undo or a preset that names it loads it first, then draws; no frame without it is taken for done.
- **Export**: an image waits for what its settings name.
- **Loading and failing**: the setting shows it is loading; failed, it says so and keeps what was asked for (a session must not lose it to
  a lost connection), and a second try loads again.
- **On by default**: such a part loads right after the start, so it is no saving of the total, and helps the first response only where
  nothing awaits it: awaited by the creation or the first view, it is one more round trip before the page is ready. Asked for with the
  start's files (`molstar.preload`), it costs no trip. The sizes here are the static start alone, not what is in before ready:
  `packages/struct/_measure/load.mjs` measures that. Which are, is listed first.
- **One file**: a build without split code carries all of it; it must work there too.

## Steps

1. **The optional passes and effects: a part, or a lazy loader** (up to 111 kB out of the start of who takes the loader). Built. Of the
   111, antialiasing is 46 (SMAA's tables) and on by default: with it from the start an app saves about 36.
2. **The backends a composition lists, each in the start or lazy.** Built. More than was measured (105 to 152 kB): the engine named both as
   its fallback too, so every composition had them; it fetches them now where none is given. What stays is the passes' shaders, in both
   languages: each pass imports both (graphics).
3. **What is drawn, by the same rule.** Particles: out of the start but for the plain list, 13 kB, which every loci names and
   `graphics/repr/util.ts` too. The features (particles, volumes, shapes) are a composition's to list already, their code lazy. Left, all
   named by the renderer or the structure representations: surfaces made on the GPU and the shared compute (40), merged and paged drawing
   (60), volumes, slices and texture meshes (24), labels (17), by files read as empty in the minimal plugin. A loader's code would come
   when the first such object is made. Each its own change, its saving measured before and after.
4. **`immutable` gone.** Built: core's state tree, the log, the snapshot list, toasts and custom properties use core's collections. The
   tree is faster with it (20,000 nodes: a walk 35 → 18 ms, opening a session 25 → 9, a build 17 → 11; 20 nodes: up to 1.5 times slower,
   microseconds).
5. **All of the graphics load after the start** (to about 600 kB). The only step that goes well under 900. The plugin and its commands
   are ready first, the canvas follows; a host that never draws loads none of it. A design first: the engine's transforms and registries
   import graphics by name throughout.

## Open questions

- Whether what is lazy today by its own choice (themes, particles, volumes) gets a form in the start too.
- The target, and what it counts: gzip or brotli, the minimal or the default composition.
- Whether 3 is worth its work if 5 is done.
- 3 and 5 change `@molstar/graphics`: agreed with those who work on it.
