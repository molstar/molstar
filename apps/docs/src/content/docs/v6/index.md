---
title: Mol* v6
description: An introduction to Mol* v6 and what to expect from its documentation.
---

Mol\* is a library and a set of apps for viewing and analyzing molecular structures and volumes. Version 6 is a rewrite
of how the library is packaged and composed, with a new viewer, Struct\*, built on a headless plugin.

<!-- prettier-ignore-start -->
:::caution[Work in progress]
These are the v6 pages written so far. For everything else, see the [v5 documentation](/docs/v5/), which describes the current release.
:::
<!-- prettier-ignore-end -->

## What changes in v6

- **A workspace of ESM packages.** The library is split into layers (`core`, `io`, `model`, `graphics`, `plugin`), each
  with its own dependencies and exports, instead of one `molstar` package with a `lib/` namespace.
- **Explicit plugin composition.** A plugin starts with empty registries, and you choose the representations, themes,
  file formats and behaviors it includes. This keeps what you do not use out of your bundle.
- **Per-app builds.** The viewer, the docking viewer, the mesoscale explorer and the other apps each own their
  dependencies and their build.
- **Struct\*, a new viewer:** a headless plugin (every action a command, with undo) and its default UI.
- **MolViewSpec** has a standalone builder package, separate from the Mol\* runtime.

## Where to find more

- The [Struct\* viewer](/struct-viewer/beta/) is the new viewer; its documentation (running it, embedding it, extending
  it) is in the [UI Storybook](/ui-storybook/), under Struct\* › Viewer › Docs.
- The graphics pages cover code that draws next to Mol\* or into its frames:
  [driving the canvas](/docs/v6/graphics/host-sync/) from a host's loop and following its frames, and
  [composition](/docs/v6/graphics/composition/) with a renderer of the host's own.
- [Representations](/docs/v6/representations/blob-surface/): so far the blob surface, its grouping methods and
  parameters.
- The [Mol\* repository](https://github.com/molstar/molstar) holds the v6 sources, with design notes and plans in its
  `.v6` folder.
- The [v5 documentation](/docs/v5/) covers the plugin, the data access tools and the extensions as of the current
  release.
- [All documentation versions](/docs/versions/).
