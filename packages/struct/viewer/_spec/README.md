# Struct\* viewer: the specification

`@molstar/struct-viewer` (`packages/struct/viewer`): the default UI over a `StructPlugin`, composed from `@molstar/ui`'s
shell and stage. This spec is the behaviour and its reasons; code comments cite its sections (`viewer › Layout`). The
code is the truth for how. Its views' sections land with their lanes (Home, Scene, Selection, …).

| File                 | What                                                                                                                                                                                                                                                        |
| -------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `spec.ts`            | `StructViewerSpec`, the parts' kinds, `DefaultStructViewerSpec` (Composition)                                                                                                                                                                               |
| `places.ts`          | `resolvePlaces`: overrides, the three order lists, EC-221 (Composition); `composePlaces`: the plugin's places model, lazy viewer parts; `placeEntries`, `menuRows` (Places)                                                                                 |
| `panes.ts`           | `StagePanes`: the stage panes' open list, `when`, marks; their chrome the chunk `pane-view.tsx` (Layout)                                                                                                                                                    |
| `overlays.tsx`       | the canvas overlays, ui's corner stack in each corner (Places)                                                                                                                                                                                              |
| `viewer.tsx`         | `createStructViewer`, `StructViewer`: creation and disposal (Composition)                                                                                                                                                                                   |
| `commands.ts`        | the `view.*` commands, mounted as the `viewer` extension (Layout)                                                                                                                                                                                           |
| `changed-marks.ts`   | `followChangedViews`: the tabs changed out of sight, marked on the shell (Layout, Changed marks)                                                                                                                                                            |
| `layout.ts`          | `layoutStore`: the port of the kept layout, the shell's `keepLayout` over it (Layout)                                                                                                                                                                       |
| `views.tsx`          | the default parts: the rail's tabs, the cards, the toolbar's buttons (Layout, Stage)                                                                                                                                                                        |
| `views/home/`        | Home: `home-model.ts`, `home-forms.ts`, `home-view.tsx` (Home)                                                                                                                                                                                              |
| `views/scene/`       | Scene: `scene-tree.ts`, its node menus `scene-menus.ts`, `scene-inspector.ts`, `scene-focus.ts`, `scene-view.tsx` (Scene), `scene-inspector-view.tsx` (its inspector), `scene-shared.tsx` (what they share)                                                 |
| `views/menu/`        | the command menu: `menu-model.ts`, `menu-view.tsx` (Command menu)                                                                                                                                                                                           |
| `views/selection/`   | Selection: `selection-model.ts`, `selection-view.tsx`; the bar and menus: `selection-bar.ts`, `selection-bar-view.tsx` (Selection)                                                                                                                          |
| `views/volume/`      | Volume: `volume-rows.ts` (Scene's rows), the chunk's `volume-inspector.ts` and `volume-view.tsx` (Volume)                                                                                                                                                   |
| `views/help/`        | Help: `help-model.ts`, `help-view.tsx`, the chunk's `help-tab.ts` (Help)                                                                                                                                                                                    |
| `views/sequence/`    | the band (`sequence-band.ts`, its chunk `band-view.ts`), the Sequence node's words and menu (`sequence-menu.ts`), its inspector (`sequence-inspector*`, `group-inspector.tsx`) (Sequence)                                                                   |
| `views/state-tree/`  | the state tree page: `state-tree-model.ts` (headless), the chunk's `state-tree-page.tsx`, its loader `state-tree-view.ts` (State tree)                                                                                                                      |
| `views/trajectory/`  | the frames' timeline (`frames.ts`), the picked group rows and framed structures (`frame-rows.ts`), the frame row (`frame-row.tsx`), its inspector, the chip and bar (`frames-bar.tsx`, `frames-views.tsx`) (Trajectory)                                     |
| `stage.tsx`          | `StructStage`, `bindStage`, `toolbarGroups` (Stage)                                                                                                                                                                                                         |
| `bands.ts`           | the bands over the canvas on the shell's bands: when they show, their content's height told (Stage)                                                                                                                                                         |
| `status.ts`          | `statusBridge`: the plugin's runs and tasks on the status column, the busy overlay (Stage)                                                                                                                                                                  |
| `playback.tsx`       | the playback bar's host pieces (Stage › Playback)                                                                                                                                                                                                           |
| `ports.ts`           | `domPorts`, `frameClock`, `domMediaPort` (Ports)                                                                                                                                                                                                            |
| `browser-storage.ts` | `browserStorage` (Ports › Browser storage)                                                                                                                                                                                                                  |
| `theme.ts`           | the UI theme, the viewer's CSS (Themes)                                                                                                                                                                                                                     |
| `parts/`             | the viewer's own controls: `logo/` (the wordmark, its glass), `splash/` (the glass large, `GlassEmptyMark`), `layer-row/`, `iso-level/`; their CSS modules generated by ui's `css.mjs` (`pnpm -C packages/struct/viewer styles`) (Stage, Layer row, Volume) |
| `_lint/`             | the visual language's lint-able subset (Visual language › Lint)                                                                                                                                                                                             |
| `host-params.ts`     | `@molstar/struct-viewer/host-params`: `readHostParams`, v5's URL parameters by name into the hosts' options and loads (Hosts › Parameters)                                                                                                                  |
| `element.ts`         | `@molstar/struct-viewer/element`: `<struct-viewer>`, `defineStructViewerElement` (Hosts › The custom element)                                                                                                                                               |
| `host.ts`            | `@molstar/struct-viewer/host`: `StructHostOptions` (v5's options), `StructHostLoad` (v5's loading calls), `createStructViewerHost` (Hosts)                                                                                                                  |

## Files

The specification is split by area; every file's headings are the sections code and tests cite, by file and heading.

| File                         | Holds                                                                                                  |
| ---------------------------- | ------------------------------------------------------------------------------------------------------ |
| [frame.md](frame.md)         | Names, composition, configuration, layout, places, the stage, the command menu, home                   |
| [scene.md](scene.md)         | Scene, volume, particles, sequence, trajectory                                                         |
| [selection.md](selection.md) | Selection, looks, snapshots, story, markdown, export                                                   |
| [layer-row.md](layer-row.md) | Layer row                                                                                              |
| [panels.md](panels.md)       | State tree, animation, settings, history and log, help, ports, themes, visual language, hosts, the app |

## Where each section is

- Names: [frame.md](frame.md)
- Composition: [frame.md](frame.md)
- Configuration: [frame.md](frame.md)
- Layout: [frame.md](frame.md)
- Places: [frame.md](frame.md)
- Stage: [frame.md](frame.md)
- Command menu: [frame.md](frame.md)
- Home: [frame.md](frame.md)
- Scene: [scene.md](scene.md)
- Volume: [scene.md](scene.md)
- Particles: [scene.md](scene.md)
- Sequence: [scene.md](scene.md)
- Trajectory: [scene.md](scene.md)
- Selection: [selection.md](selection.md)
- Looks: [selection.md](selection.md)
- Layer row: [layer-row.md](layer-row.md)
- Snapshots: [selection.md](selection.md)
- Story: [selection.md](selection.md)
- Markdown: [selection.md](selection.md)
- Export: [selection.md](selection.md)
- State tree: [panels.md](panels.md)
- Animation: [panels.md](panels.md)
- Settings: [panels.md](panels.md)
- History and Log: [panels.md](panels.md)
- Help: [panels.md](panels.md)
- Ports: [panels.md](panels.md)
- Themes: [panels.md](panels.md)
- Visual language: [panels.md](panels.md)
- Hosts: [panels.md](panels.md)
- The app: [panels.md](panels.md)
