# Debug helpers: the Struct\* entries

`@molstar/debug-helpers-extension`'s Struct\* entries: v5's five canvas helpers (bounding spheres, clip objects, mesh
normals, image edges, direct-volume edges: eight options, all off) drawn over the scene, switched in Settings. The
helpers (`bounding-sphere-helper.ts`, `clip-object-helper.ts`, `mesh-helper.ts`, `image-helper.ts`,
`direct-volume-helper.ts`) and the v5 behavior (`index.ts`) are the package's own and stay as they are. This spec is for
the Struct\* code (`src/struct-plugin.ts`, `src/struct-viewer.tsx`, `src/struct/`); code comments cite its sections.

## Two entries, both lazy

- `./struct-plugin` exports `DebugHelpers` (a `LazyStructExtension`) and the ids; `./struct-viewer` exports
  `DebugHelpersViews` (a `LazyStructViewerExtension`'s sibling: a `StructViewerExtension`) and `loadDebugSection`. The
  stubs import `src/struct/ids.ts` only. Why: the helpers pull the graphics layer's scenes and meshes; none of it is in
  the app's start.
- Biome holds both entries and `src/struct/` to core, graphics, the Struct\* plugin and viewer and ui (no
  `@molstar/plugin`): the canvas is reached through the engine hook's `engine.behaviors.canvas3d.attached`.

## Plugin part

- **`debug-helpers.set { <option>? }`** (category Debug, effect `view`, no step): sets the named options, an absent one
  keeps its value. The eight options are v5's params by name (`sceneBoundingSpheres`, `visibleSceneBoundingSpheres`,
  `objectBoundingSpheres`, `instanceBoundingSpheres`, `clipObjects`, `meshNormals`, `imageEdges`, `directVolumeEdges`),
  off by default, never saved (a developer's tool, not part of a look or a session).
- **The model** (`plugin.models.ext['debug-helpers'].debug`, `debugModelOf`): `options`, a state of the eight booleans.
- **The engine hook** registers the five helpers on the debug registry of each canvas attached (a view's: again after a
  detach and an attach), writes the options to it as they change and asks the canvas to draw; undone with the extension
  (the helpers unregistered, their scenes cleared). A canvas without a registry (a stand-in) gets none.

## Viewer part

- **The Settings section** "Debug helpers" (`debug-helpers.section.helpers`, `settings-section`, folded): the eight
  options as a form (`ParamsForm`), a change the command; shown while Settings is open. Its first mount loads the plugin
  part (the form reads its model, and follows a command from elsewhere). Why not hidden outside a debug mode: a viewer
  section has no `when`, and the section is folded and off by default.
