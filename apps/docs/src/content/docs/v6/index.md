---
title: Mol* v6
description: What Mol* v6 is, how far along it is, and where to start.
---

Mol\* is a library and a set of apps for viewing and analyzing molecular structures and volumes. Version 6 changes how
the library is packaged and put together: it is a set of ESM packages under the `@molstar` scope, a plugin holds only
what you list in its spec, and each app owns its build. It also brings two new modules, Struct\* (a structure viewer
built on a headless plugin) and Seq\* (a sequence viewer).

<!-- prettier-ignore-start -->
:::caution[Work in progress]
v6 is in development. Nothing of it is on npm yet ([how to check](/docs/v6/start/installation/#which-version-to-write)); pre-releases
will come under the `dev` tag, and APIs can change between them. For production, use 5.x and the [v5 documentation](/docs/v5/).
:::
<!-- prettier-ignore-end -->

## What changes in v6

- **Packages by layer.** The library is split into packages that depend on each other in one direction: `@molstar/core`
  (utilities, data structures, maths, tasks, state), `@molstar/io` (parsers and writers), `@molstar/model` (models,
  formats, properties, queries), `@molstar/graphics` (WebGL and WebGPU, geometry, themes, representations, the canvas)
  and `@molstar/engine` (the plugin engine: `PluginContext`, the state tree, transforms). The classic React UI, headless
  rendering, MolViewSpec, the query languages, the extensions, the CLIs and the servers are packages of their own. Every
  public package has the same version.
- **ESM only.** Packages ship ES modules with TypeScript declarations, for Node and for bundlers, and the `molstar`
  package keeps a browser build you can use without a build step. There is no CommonJS build. Node 22.13 or later.
- **Explicit plugin composition.** A plugin starts with empty registries and holds the formats, representations, themes,
  presets and actions that its spec lists. Full defaults are one import away; a slim plugin leaves out what it does not
  use, and so does its bundle. See [Plugin composition](/docs/v6/library/plugin-composition/).
- **A rendering-backend boundary.** GPU resources, scenes, passes and readback sit behind a boundary in
  `@molstar/graphics`. WebGL stays, and a WebGPU backend runs next to it.
- **Per-app builds.** The Viewer, the Mesoscale Explorer, MVS Stories and the other apps and examples each own their
  dependencies and build.
- **Struct\* and Seq\*.** Struct\* is the v6 structure viewer: a headless plugin on the Mol\* plugin engine
  (`@molstar/engine`) and a new UI that replaces the classic React one; Seq\* is a sequence viewer. Both are built on
  the shared `@molstar/ui` package. The classic plugin UI and Viewer stay available (`@molstar/plugin-ui-v5`,
  `@molstar/viewer-v5`). See [Struct\*](/docs/v6/viewers/struct/).
- **MolViewSpec and the query languages stand alone.** `@molstar/mvs-builder` writes and validates MolViewSpec files
  without the Mol\* runtime, and `@molstar/struct-query-language` holds MolScript and the PyMOL, VMD, ChimeraX and Jmol
  transpilers. See [MolViewSpec](/docs/v6/molviewspec/) and the [query languages](/docs/v6/selections/query-language/).

## Where to start

- **Start here**: [installation](/docs/v6/start/installation/) (where to start: Struct\*, the classic plugin or the
  library, and how the packages fit), [a first viewer](/docs/v6/start/first-plugin/) in a page,
  [a page to send or to put on the web](/docs/v6/start/on-the-web/) with the `molstar-app` command, and
  [migrating from v5](/docs/v6/start/migrating-from-v5/).
- **Viewers**: [Struct\*](/docs/v6/viewers/struct/), the new structure viewer, and [Seq\*](/docs/v6/viewers/seq/), the
  sequence viewer; their full documentation and live examples are in the
  [UI Storybook](https://molstar.org/ui-storybook/).
- **[Selections and commands](/docs/v6/selections/)**: which atoms you mean, in PyMOL's, VMD's or ChimeraX's words, in
  words of your own, or in code.
- **MolViewSpec**: [writing and loading](/docs/v6/molviewspec/) scenes, and
  [a story in a web page](/docs/v6/molviewspec/story-in-a-page/).
- **Library**: [plugin composition](/docs/v6/library/plugin-composition/),
  [headless rendering](/docs/v6/library/headless/) and [video export](/docs/v6/library/video-export/).
- **Graphics**: code that draws next to Mol\* or into its frames, [driving the canvas](/docs/v6/graphics/host-sync/)
  from a host's loop and [composition](/docs/v6/graphics/composition/) with a renderer of the host's own; screen
  effects, colour and light, and the [blob surface](/docs/v6/graphics/blob-surface/).
- **Tools and servers**: the [command-line tools](/docs/v6/tools/command-line/) and the
  [servers](/docs/v6/tools/servers/).
- **Contributing**: [the workspace](/docs/v6/contributing/workspace/), tests, apps and releases.
- The [v5 documentation](/docs/v5/) describes the current release; [all documentation versions](/docs/versions/).
