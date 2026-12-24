## Struct\*

- What the canvas can draw with (occlusion, shadow, outline, bloom, antialiasing, illumination, multi-sampling, …) is a
  part a composition names: `Canvas.with({ parts })` with the part itself, its code in the start, or its lazy loader,
  which shows in the settings and loads at the first use. `FullStructPluginSpec(canvas)` is every feature with the
  canvas given; the default spec has every part in the start
- A composition lists the graphics backends its canvas may draw with, in the order tried: `Canvas.with({ backends })`,
  one or both, each in the start or lazy. The default spec has both in the start; where none is listed both are lazy and
  a page fetches the one it draws with. The settings offer what is listed
- The minimal plugin: 1,375 → 1,013 kB gzipped. Of the canvas's parts it has antialiasing and multi-sampling
- The Struct\* app fetches one graphics backend, and the effects that are off by default when they are first turned on
  (its start: 1,522 kB gzipped); a setting says while its code loads, and when it could not be loaded
- The app keeps its settings (the graphics backend, the layout, the keys, …) in the browser between visits, unless
  embedded; forgotten in Settings › Storage. A host opts in: `browserStorage()` as `createStructPlugin`'s `storage`
- A viewer host given its own plugin spec does not carry the default one's code

## UI

- A params form's row takes a note under it (`note`): what a person should know of a setting, read out as it changes

## Plugin

- [Breaking] The state tree's child sets, `plugin.log.entries`, `plugin.managers.snapshot.state.entries` and
  `plugin.managers.toast.state.entries` are collections of `@molstar/core/data/immutable`, not of immutable.js
- The default graphics backends load when a canvas is first made, unless `PluginConfig.General.GraphicsBackends` gives
  others: a bundle that gives its own no longer carries both (in a build that splits code; the bare engine, minimal:
  1,092 → 794 kB gzipped)
- [5.x] `PluginStateSnapshotManager`: replacing, moving or removing a snapshot by an id already replaced no longer
  changes the last one

### Migration

- immutable.js is no longer a dependency of the packages: declare it where you use it. `List` is a `Vector`:
  `entries.toArray()` first for `map`, `some`, `filter` and `findIndex`, `remove(index)` for `delete(index)`, no
  negative index, no `for…of` over it. A child set (`tree.children.get(ref)`) has `size`, `has`, `first`, `forEach`,
  `values` and `toArray`; `map` is `toArray().map`, a mutable one's `remove` is `delete`. The toasts are an
  `OrderedHashMap`: `size` for `count()`, `delete` for `remove`. `forEach` does not stop at a `false`: use
  `for (const ref of children.values())`

## Core

- The state tree uses `@molstar/core/data/immutable`: with 20,000 nodes a walk 35 → 18 ms, `StateTree.fromJSON` 25 → 9
  ms, building 17 → 11 ms

## Model

- A particle list's nesting and tile code (`particle-nesting`) is in a bundle only where a list with templates is made
