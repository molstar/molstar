## Struct\*: the headless plugin

- `@molstar/struct-plugin`: `createStructPlugin` with features, extensions, overrides and `Feature.with`; async feature wiring and disposal; commands as undoable steps (groups, gestures, `history.*`), a typed `plugin.api`, a coded log with issues, and `@molstar/struct-plugin/testing`.
- Struct\*: the scene model and the Data, Scene, Structure, Component, Representation and Camera features.
- `@molstar/core` state: `StateBuilder.To.untag(tags)` removes tags from a node, replayed on a rebase.
- Struct\* plugin: the read policy by origin over the assets port (bounds, plain text, redaction, safe links, the unknown-hosts prompt's model) and the settings and storage stores with `settings.*` and `storage.*`, in the default and minimal specs.
- `@molstar/core`: `checkLocation` returns whether a location was relative, decided on what the parser reads; `normalHost`, `isSizeLimit`, `isRefusedRedirect` and `bounded` are exported for policies built on core's.
- Struct\* plugin: one `Target` type with a reader (keywords, addresses, `@node`, named selections, MolScript; PyMOL, VMD and Jmol loaded with the query-languages feature), the live selection, named selections, focus and measurements.
- Struct\* plugin: sessions (save and open, a file's reads narrowed to the file, request headers never saved, the v5 translator reporting what it drops), snapshots, links and playback with `session.*` and `snapshot.*`.
- Struct\* plugin: presets, themes as providers, style layers and scene defaults with `look.*`; a preset replaces the load's components and is one undo step.
- Struct\* plugin: first-class behaviors: `plugin.behaviors`, the `behavior.*` commands, `StructFeature.behaviors` and overrides by behavior id; `config.scene.switch.focus` and `config.properties.autoAttach` become `focus.behavior.on-switch` and `scene.behavior.properties-on-load`; `core.behavior.keep-light` with `session.keep-light` is the light restore's only switch (`config.persist.restore.enabled` removed).
- Struct\* plugin: `plugin.events` (a stream per event kind, extension events) and `plugin.on` with surface, button and modifier filters; the hover feature (hover per surface, label lines, highlight channels and marks); the pointer bindings as `core.behavior.pointer-bindings`.
