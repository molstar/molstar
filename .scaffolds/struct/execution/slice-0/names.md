# NAMES, round 1: the names the code mocks invented (2026-11-25)

Base `struct-viewer` at `374995fd4`. **Invented** = exported from `packages/struct/storybook/src/_stories/design/code/api/`
and named in no draft before the code mocks (`fa2cf32d1^`, `execution/foundations/drafts/`); a name the mocks put into
a design afterwards (`96ebb2c8e`, the promotion) is still invented. Names a later design commit gave together with its
design (`ParticleReprType`, `ParticleTargetSource`: particles; `TaskContext`, `RunTaskOptions`: `runTask`) are not.

**Shape** (frozen at GATE 1, plan Re-plan 2026-11-25): the plugin object, the models, the commands' structure, the
spec composition, the extension entries and places. **small**: a name only; lands with its need after the gate.

**Checked**: 296 exports, 226 command ids, 155 config leaves (677). **Listed**: 125 exports (51 shape, 74 small;
13 renames recommended), 2 `@molstar/ui` names (UI-NOW), 5 config items. Every command id is drafted (the areas'
verb lists in commands.md; `particles.set-source`, `set-unit-cell`, `set-tiles` came with the particles design).

## The renames recommended (the rest: keep)

| Name | Shape? | To | Why |
|---|---|---|---|
| `StructCommands` | SHAPE | `StructCommandTable` | review C1 dropped a `StructCommands` *wrapper* of `plugin.commands`; the table under that name reads as the object |
| `CommandManagerRun` | SHAPE | folded into `StructCommandManager`, unexported | C1: `plugin.commands` *is* ui's `CommandManager`; after UI-NOW only the typed overload is Struct*'s; near ui's `CommandRun` |
| `CamerasModel` | SHAPE | `CameraModel`; the per-view (drafted) `CameraModel` → `ViewCamera` | every model is `<key>Model`; the two differ by one letter. Touches a drafted name: the author's word |
| `StructLog` | SHAPE | none: `models.log` typed `LogModel` | as `history: HistoryModel`; plugin-context.md already says ui's `LogModel` |
| `AtomMenuRowsPlace` | SHAPE (place) | `AtomMenuPlace` | its discriminant is `'atom-menu'` |
| `CommandId` | small | `StructCommandId` | ui keys commands by plain `id: string`; the typed id is Struct*'s |
| `SessionLevelName` | small | `SessionLevel` | session.md's word; no other literal union has `Name` |
| `FilesOpenResult` | small | `LoadFilesResult` | pairs with `LoadFilesArgs`, `data.load-files` |
| `Surface` | small | `InteractionSurface` | in Mol\* `Surface` reads as a molecular surface |
| `LinkEvent` | small | `LinkTrigger` | `*Event` elsewhere is a payload (`HoverEvent`) |
| `ReadLink` | small | `ParsedLink` | reads as a verb beside `readLink()` |
| `MvsExtension` | small | `MvsLoadingExtension` | the engine type is `MolstarLoadingExtension`; "extension" alone collides with `StructExtension` |
| `V5TranslateContext` | small | `V5TranslatorContext` | pairs with `V5Translator`, as `StructFeatureContext` |

## `@molstar/ui` names UI-NOW lands (one answer covers both)

| Name | Where | Recommendation | Why |
|---|---|---|---|
| `CommandEffect` | `api/commands.ts`; ui `commands/types.ts` (UI-NOW) | keep | fits ui's `Command*` family |
| `RunOptions` | `api/commands.ts` (drafted, Struct*'s: origin, confirm, gesture, onProgress); ui (UI-NOW: signal, dryRun) | ui: `CommandRunOptions`; Struct*: `StructRunOptions extends CommandRunOptions` | ui exports `CommandRun`, `CommandResult`; two `RunOptions` of different shape in one import is a trap; as `StructCommand extends CommandDefinition` |

Changelog line if renamed: "`@molstar/ui`: `CommandManager.run(id, args, options: CommandRunOptions)`; `CommandEffect`."

## Config items (all small)

| Item | Draft said | Recommendation |
|---|---|---|
| `config.security.app`, `.embedded`, `.node` | `config.security.<host>` | keep (security.md's three hosts) |
| `config.sequence.syncLimits.residues` | `config.sequence.residueLinkMax` | keep (one group with Seq\*'s `DefaultSyncLimits`) |
| `config.snapshot.playDelayMs` | `config.snapshots.playDelayMs` | keep (singular, as `config.snapshot.include`; views.md already says it) |
| `config.volume.streaming.server` | `config.data.volumeStreaming.server` | keep (formats.md already says it) |
| leaves under drafted parents: `interaction.labels.delayMs.{core,extensions}`, `data.providers.{pdb,emdb,map}`, `data.volume.isoLevel.{value,unit}`, `persist.{sessions.maxBytes,restore.enabled,layout.maxBytes,presets.maxBytes}` | the parent | keep |

## Drift notes (design questions, not renames)

1. **`group` and `describe` on `plugin.commands`** (SHAPE): UI-NOW lands only `run` in ui; `group` (several runs, one
   step) and `describe` stay a Struct* overlay on ui's manager, the wrapper C1 dropped. In ui, or Struct*'s?
2. **Slots and places, two vocabularies for one spot** (SHAPE, composition): the viewer spec's closed slots
   (`SlotContribution.slot`: `home.import`, `export.image`, `scene.other`, `inspector:<kind>`) and the extension places
   (`place: 'home-import'`, `'export-output'`, `'scene-row'`, `'inspector-section'`); extensions.md says one list.
   One list and one spelling, or say how they differ.
3. **`plugin.models.themes`** (SHAPE): the key was added by the mocks (the drafts had theme providers under
   `registries`) and folded into plugin-context.md without being asked. Confirm.
4. **`ClickEvent.effect`** (a field): "the command the binding ran" beside `CommandEffect`; recommended `command`.

## Every invented export

| Name | Shape? | Declared; used (other api files, examples, designs) | What | Recommendation | Why |
|---|---|---|---|---|---|
| `DeviceSettings` | small | `api/canvas.ts`; api/models  | the device preferences (`models.settings.device`) | keep | canvas.md's word ("the device"); never in a session |
| `CamerasModel` | SHAPE | `api/canvas.ts`; api/models  | `plugin.models.camera`: a camera per view and its history | rename `CameraModel` (and the per-view alias `CameraModel` → `ViewCamera`) | every other model is `<key>Model` (`looks` → `LooksModel`); `CamerasModel`/`CameraModel` differ by one letter. Fallback: keep both |
| `AnimationModel` | SHAPE | `api/canvas.ts`; api/models  | `plugin.models.animation` | keep | `<key>Model`, as `@molstar/ui`'s `HistoryModel`, `LogModel` |
| `ImageSizePreset` | small | `api/canvas.ts`; api/viewer  | 'viewport' | 'hd' | … for `ImageRequest.size` | keep | canvas.md's "a preset or { width, height }" |
| `ImageResult` | small | `api/canvas.ts`; api/commands,plugin design/commands | `export.image`'s result (Blob or bytes) | keep | pairs with drafted `ImageRequest` |
| `ExportPlan` | small | `api/canvas.ts`; api/commands design/commands | `export.image`'s dry run (size, tiles, effects off, bytes) | keep | commands.md says "the plan" |
| `ExportModel` | SHAPE | `api/canvas.ts`; api/models  | `plugin.models.export` | keep | `<key>Model` |
| `CommandEffect` | small (in @molstar/ui by UI-NOW) | `api/commands.ts`; — | commit / view / transient / read / output / history | keep | fits ui's `Command*` family (`CommandDefinition`, `CommandResult`, `CommandGroup`); the definition's field is `effect` |
| `SceneDiff` | small | `api/commands.ts`; design/commands | a dry run's answer: refs added, removed, changed | keep | says what it is; folded into commands.md |
| `StructCommands` | SHAPE | `api/commands.ts`; design/commands | the command table: each built-in id → { args, result } | rename `StructCommandTable` | the drafts' review C1 / phase-1 hand-off dropped a `StructCommands` *wrapper* of `plugin.commands`; reusing the name for the table reads as that object. commands.md calls it "the typed command table" |
| `StyleLayerKind` | small | `api/commands.ts`; api/themes design/commands | 'color' | 'transparency' | 'emissive' | 'substance' | 'clipping' | keep | themes.md's "style layers" and their kinds |
| `CameraState` | small | `api/commands.ts`; api/canvas design/commands | position, target, up, fov, projection, near, far, radius | keep | the engine's word; `camera.snapshot`'s result |
| `CanvasLookPatch` | small | `api/commands.ts`; design/commands | a deep patch of `CanvasLook` for `canvas.set` | keep | `CanvasLook` drafted |
| `CommandId` | small | `api/commands.ts`; — | `keyof StructCommands` | rename `StructCommandId` | `@molstar/ui` commands are keyed by plain `id: string`; the typed id is Struct*'s (as `StructCommand`, `StructCommandContext`) |
| `ArgsOf` | small | `api/commands.ts`; — | args of a command id | keep | TypeScript's `ReturnType`/`Parameters` idiom; host writes `ArgsOf<'data.load-entry'>` |
| `ResultOf` | small | `api/commands.ts`; — | result of a command id | keep | as `ArgsOf` |
| `DryRunOf` | small | `api/commands.ts`; — | a dry run's value per id | keep | as `ArgsOf` |
| `RunRest` | small | `api/commands.ts`; design/commands | `run`'s typed rest args (plumbing) | keep (a host never writes it; could stay unexported) | internal helper; no design word |
| `RunResult` | small | `api/commands.ts`; design/commands | `run`'s typed value given options (plumbing) | keep | internal helper; does not clash: ui's is `CommandResult` |
| `CommandManagerRun` | SHAPE | `api/commands.ts`; — | what Struct* adds to ui's `CommandManager` (`run`, `group`, `describe`) | fold into `StructCommandManager`, stop exporting | the direction of review C1 and the phase-1 hand-off ("`plugin.commands` is the `CommandManager`, drop any wrapper"); once UI-NOW lands `run` in ui it is only Struct*'s typed overload. Too close to ui's `CommandRun` (a running run) |
| `StructCommandManager` | SHAPE | `api/commands.ts`; api/plugin  | the type of `plugin.commands`: ui's `CommandManager<StructCommandContext>` typed by the table | keep | the Struct* prefix as `StructCommand`, `StructPlugin` |
| `ApiFn` | small | `api/commands.ts`; — | one `plugin.api.<area>.<fn>` | keep | plumbing under `StructApi` (drafted) |
| `ConfigPatch` | small | `api/config.ts`; — | a deep-partial of a config | keep | generic; `@molstar/core` has no deep-partial to reuse (checked) |
| `PaletteName` | small | `api/config.ts`; api/themes  | 'default' | 'standard' | 'colorblind' | string | keep | themes.md's palettes by name |
| `SessionLevelName` | small | `api/config.ts`; api/commands,session design/commands | 'data' | 'scene' | 'behaviors' | 'sequences' | 'selections' | 'camera' | rename `SessionLevel` | session.md says "levels"; other literal unions carry no `Name` (`Granularity`, `Surface`, `QueryLanguage`) |
| `StructPluginConfigPatch` | SHAPE (composition) | `api/config.ts`; api/spec examples/composition design/composition | what `StructPluginSpec.config` carries | keep | pairs with drafted `StructPluginConfig`, `DefaultStructPluginConfig` |
| `EngineBehavior` | small | `api/engine.ts`; api/spec design/composition | opaque engine behavior (spec `PluginSpec.Behavior`) | keep | the `Engine*` prefix of drafted `EnginePluginSpec` |
| `EngineConfigItem` | small | `api/engine.ts`; api/spec  | opaque engine config item | keep | as above |
| `EnginePluginContext` | small | `api/engine.ts`; api/spec design/composition | the opaque engine (`PluginContext`) | keep | as above |
| `MvsExtension` | small | `api/engine.ts`; api/spec examples/plugin-context design/plugin-context,composition | opaque MolViewSpec runtime extension for `engineHook` | rename `MvsLoadingExtension` | the real type is `@molstar/mvs/runtime`'s `MolstarLoadingExtension`; "extension" alone collides with `StructExtension` |
| `StructEventKind` | small | `api/events.ts`; api/plugin design/plugin-context | the keys of `plugin.events` | keep | used by `plugin.on` (folded into plugin-context.md) |
| `InputState` | small | `api/events.ts`; api/models  | modifiers and buttons held (`models.input`, `models.drag`) | keep | a value type, as `HoverState` |
| `PlaceContext` | SHAPE (places) | `api/extensions.ts`; api/viewer examples/extensions design/extensions | what every place's view gets (`plugin`) | keep | already in extensions.md's text and example |
| `SceneRowPlace` | SHAPE (places) | `api/extensions.ts`; — | place 'scene-row' | keep | `<Place>Place` from the place list's names |
| `InspectorSectionPlace` | SHAPE (places) | `api/extensions.ts`; — | place 'inspector-section' | keep | as above |
| `StagePanePlace` | SHAPE (places) | `api/extensions.ts`; — | place 'stage-pane' | keep | as above |
| `CardPlace` | SHAPE (places) | `api/extensions.ts`; — | place 'card' | keep | as above |
| `CanvasOverlayPlace` | SHAPE (places) | `api/extensions.ts`; — | place 'canvas-overlay' | keep | as above |
| `ToolModePlace` | SHAPE (places) | `api/extensions.ts`; — | place 'tool-mode' | keep | as above |
| `AtomMenuRowsPlace` | SHAPE (places) | `api/extensions.ts`; — | place 'atom-menu': rows of the atom menu | rename `AtomMenuPlace` | its discriminant is `'atom-menu'`; the rows are its field |
| `ExportOutputPlace` | SHAPE (places) | `api/extensions.ts`; — | place 'export-output' | keep | as above |
| `ExportSectionPlace` | SHAPE (places) | `api/extensions.ts`; — | place 'export-section' | keep | as above |
| `HomeImportPlace` | SHAPE (places) | `api/extensions.ts`; — | place 'home-import' | keep | as above |
| `LoadOptionPlace` | SHAPE (places) | `api/extensions.ts`; — | place 'load-option' | keep | as above |
| `RailTabPlace` | SHAPE (places) | `api/extensions.ts`; — | place 'rail-tab' (the draft's "conditional rail tab") | keep | as above |
| `PalettePrefixPlace` | SHAPE (places) | `api/extensions.ts`; — | place 'palette-prefix' | keep | as above |
| `SequenceTrackPlace` | SHAPE (places) | `api/extensions.ts`; — | place 'sequence-track' | keep | as above |
| `LabelLinePlace` | SHAPE (places) | `api/extensions.ts`; — | place 'label-line' | keep | as above |
| `SettingsSectionPlace` | SHAPE (places) | `api/extensions.ts`; — | place 'settings-section' | keep | as above |
| `PresetChoice` | small | `api/formats.ts`; — | a preset at load: an id, or id + params | keep | presets.md: loads take `preset`, `hierarchy` |
| `StructureLoadOptions` | small | `api/formats.ts`; — | label, hierarchy, preset, assembly, models of every structure load | keep | the base of the `Load*Args` |
| `EntrySource` | small | `api/formats.ts`; — | 'pdb' | 'pdb-ihm' | 'afdb' | 'model-archive' | string | keep | formats.md's sources |
| `LoadEntryArgs` | small | `api/formats.ts`; api/commands design/commands | `data.load-entry`'s args | keep | `Load<Verb>Args` per `data.load-*` id, as drafted `SessionOpenArgs` |
| `LoadUrlArgs` | small | `api/formats.ts`; api/commands design/commands | `data.load-url`'s args | keep | as above |
| `LoadDataArgs` | small | `api/formats.ts`; api/commands design/commands | `data.load-data`'s args | keep | as above |
| `LoadFilesArgs` | small | `api/formats.ts`; api/commands design/commands | `data.load-files`'s args | keep | as above |
| `LoadTrajectoryArgs` | small | `api/formats.ts`; api/commands design/commands | `data.load-trajectory`'s args | keep | as above |
| `LoadVolumeArgs` | small | `api/formats.ts`; api/commands design/commands | `data.load-volume`'s args | keep | as above |
| `LoadMvsArgs` | small | `api/formats.ts`; api/commands design/commands | `data.load-mvs`'s args | keep | as above |
| `LoadSvsArgs` | small | `api/formats.ts`; api/commands design/commands | `data.load-svs`'s args | keep | as above |
| `LoadResult` | small | `api/formats.ts`; api/commands design/commands | every load's one result shape | keep | formats.md "one result shape" |
| `FilesOpenResult` | small | `api/formats.ts`; api/commands design/commands | `data.load-files`'s result (what each file became) | rename `LoadFilesResult` | pairs with `LoadFilesArgs` and the id `data.load-files` |
| `FormatCategory` | small | `api/formats.ts`; — | 'structure' | 'volume' | 'particles' | … | keep | formats.md's registry |
| `FormatsModel` | SHAPE | `api/formats.ts`; api/models  | `plugin.models.formats` | keep | `<key>Model` |
| `LoadAction` | small | `api/formats.ts`; — | an entry of the load-action registry | keep | the model key `loadActions` (drafted) |
| `LoadActionsModel` | SHAPE | `api/formats.ts`; api/models  | `plugin.models.loadActions` | keep | `<key>Model` |
| `SessionSummaryModel` | SHAPE | `api/formats.ts`; api/models  | `plugin.models.session` | keep | not `SessionModel`: it is the summary, not the session tree |
| `AnnotationsModel` | SHAPE | `api/formats.ts`; api/models  | `plugin.models.annotations` | keep | `<key>Model` |
| `Surface` | small | `api/interaction.ts`; api/events  | 'canvas' | 'scene' | 'sequence' | 'selection' | 'command' | an extension's | rename `InteractionSurface` | in a molecular library `Surface` reads as a molecular surface (a representation type); interaction.md's word is "surface" of an interaction |
| `ParticleHover` | small | `api/interaction.ts`; — | a hovered particle (list, index, frame) | keep | not a `Target`, said in scene-model.md |
| `HoverState` | small | `api/interaction.ts`; design/interaction | one surface's hover | keep | events.md's "state" |
| `HoverModel` | SHAPE | `api/interaction.ts`; api/models  | `plugin.models.hover` | keep | `<key>Model` |
| `HighlightChannel` | small | `api/interaction.ts`; — | 'hover' | 'link' | 'preview' | 'search' | 'measurement' | `marks.<owner>` | keep | interaction.md's channels |
| `HighlightModel` | SHAPE | `api/interaction.ts`; api/models  | `plugin.models.highlight` | keep | `<key>Model` |
| `LinkEvent` | small | `api/markdown.ts`; — | 'click' | 'enter' | 'leave' of a description link | rename `LinkTrigger` | `*Event` elsewhere is an event payload (`HoverEvent`, `ClickEvent`); this is which gesture fires the link |
| `ReadLink` | small | `api/markdown.ts`; — | what `readLink(href)` makes of a link | rename `ParsedLink` | "ReadLink" reads as a verb beside the function `readLink` |
| `AudioModel` | SHAPE | `api/markdown.ts`; api/models  | `plugin.models.audio` | keep | `<key>Model` |
| `SettingsModel` | SHAPE | `api/models.ts`; — | `plugin.models.settings` | keep | `<key>Model` |
| `MeasurementsModel` | SHAPE | `api/models.ts`; — | `plugin.models.measurements` | keep | `<key>Model` |
| `TrajectoryModel` | SHAPE | `api/models.ts`; — | `plugin.models.trajectory` | keep | `<key>Model` |
| `StoreName` | small | `api/persistence.ts`; — | 'settings' | 'keymap' | 'layout' | 'presets' | 'sessions' | 'restore' | keep | persistence.md's stores |
| `StorageCode` | small | `api/persistence.ts`; — | `struct.storage.*` codes | keep | as `SecurityCode` |
| `ManualClock` | small | `api/plugin.ts`; design/plugin-context | the default clock a test steps | keep (folded into in plugin-context.md, never asked) | pairs with drafted `StructClock` |
| `manualClock` | small | `api/plugin.ts`; examples/canvas design/canvas,plugin-context | `/testing`: a clock a test steps | keep (folded into canvas.md, plugin-context.md, never asked) | as above |
| `PresetApplyMode` | small | `api/presets.ts`; api/commands design/commands | 'keep-mine' | 'replace' | 'add' | keep | `config.presets.applyMode` |
| `PresetNode` | small | `api/presets.ts`; — | a preset's result node (`repr` `Node`) | keep | presets.md: nodes out |
| `StructCode` | small | `api/reporting.ts`; — | the specific code `struct.<area>.<what>` | keep | reporting.md's "specific code"; beside `StructErrorCode` |
| `TasksModel` | SHAPE | `api/reporting.ts`; api/models  | `plugin.models.tasks` | keep | `<key>Model` |
| `StructLogEntry` | small | `api/reporting.ts`; api/events design/reporting | ui's log entry with code, count, context, action | keep | extends ui's `LogEntry` |
| `StructLog` | SHAPE | `api/reporting.ts`; api/models  | `plugin.models.log` (alias of ui's `LogModel`) | rename: drop the alias, type the key as `LogModel` | plugin-context.md says "`@molstar/ui`'s `LogModel`", as `history: HistoryModel` |
| `IssuesState` | SHAPE (plugin object) | `api/reporting.ts`; api/plugin  | `plugin.issues` | keep | a `ReadonlyState` alias; the key is drafted |
| `SceneComponent` | small | `api/scene.ts`; design/scene-model | a component: its target, label, tags | keep (folded into scene-model.md explains it, never asked) | `Component` is the built-in feature |
| `PropertyStatus` | small | `api/scene.ts`; — | absent / computing / ready / failed | keep | scene-model.md's lifecycle |
| `PropertiesModel` | SHAPE | `api/scene.ts`; api/models  | `plugin.models.properties` | keep | `<key>Model` |
| `CellsModel` | SHAPE | `api/scene.ts`; api/models  | `plugin.models.cells` | keep | `<key>Model` |
| `VolumesModel` | SHAPE | `api/scene.ts`; api/models  | `plugin.models.volumes` | keep | `<key>Model` |
| `ParticleTargetInfo` | small | `api/scene.ts`; — | one target of a particle list | keep | as `ThemeInfo`, `PresetInfo` |
| `ParticlesModel` | SHAPE | `api/scene.ts`; api/models  | `plugin.models.particles` | keep | `<key>Model` |
| `StructOrigin` | small | `api/security.ts`; api/commands,events,viewer  | who asked: person, host, url, file, link, script | keep | `RunOptions.origin`; the plugin's prefix |
| `ReadOrigin` | small | `api/security.ts`; — | the origins a read is judged by | keep | security.md |
| `HostSecurityDefaults` | small | `api/security.ts`; api/config  | one policy per origin, per host | keep | security.md "Defaults by host" |
| `PolicyAssetManager` | small | `api/security.ts`; — | the policy-checking asset manager | keep | core's `AssetManager` + the policy |
| `SecurityCode` | small | `api/security.ts`; — | `struct.security.*` codes | keep | as `StorageCode` |
| `SessionNode` | small | `api/session.ts`; — | a session tree node (`repr` `Node`) | keep | session.md |
| `SessionOpenArgs` | small | `api/session.ts`; api/commands design/commands | `session.open`'s args | keep | drafted pattern |
| `SessionSaveArgs` | small | `api/session.ts`; api/commands design/commands | `session.save`'s args | keep | as above |
| `SavedFile` | small | `api/session.ts`; api/commands design/commands | a file the plugin made | keep | the `files` port saves it |
| `SessionOpenReport` | small | `api/session.ts`; api/commands design/commands | what an open made and could not | keep | session.md "the report" |
| `SnapshotStep` | small | `api/session.ts`; — | a step of the story | keep | session.md "snapshots as steps" |
| `SnapshotsModel` | SHAPE | `api/session.ts`; api/models  | `plugin.models.snapshots` | keep | `<key>Model` |
| `V5Cell` | small | `api/session.ts`; — | a v5 cell as the translator reads it | keep | pairs with drafted `V5Translator` |
| `V5TranslateContext` | small | `api/session.ts`; — | what a `V5Translator` is given | rename `V5TranslatorContext` | pairs with `V5Translator`, as `StructFeatureContext` with `StructFeature` |
| `EngineEntries` | SHAPE (extension entries) | `api/spec.ts`; — | `StructFeature.engine`: registry, behaviors, config | keep | plugin-context.md's `engine: { registry, behaviors, config }` |
| `EngineRegistrar` | SHAPE (extension entries) | `api/spec.ts`; — | `engineHook`'s registrar | keep | plugin-context.md's "a registrar" |
| `BuiltInFeature` | SHAPE (composition) | `api/spec.ts`; — | a built-in feature with `with(options)` | keep | composition.md's "built-in features" |
| `RemoteStates` | SHAPE (composition) | `api/spec.ts`; — | the opt-in feature `remote-states` | keep | PascalCase of its id, as `Snapshots`, `StateTree` |
| `QueryLanguage` | small | `api/target.ts`; api/config  | 'molscript' | 'pymol' | 'vmd' | 'jmol' | string | keep | selection.md's query languages |
| `TargetInput` | small | `api/target.ts`; api/commands,viewer design/commands | a `Target` or its text | keep (folded into commands.md's table uses it 40×, never asked) | what every command takes |
| `TargetReader` | SHAPE (plugin object) | `api/target.ts`; api/commands,plugin design/plugin-context | `plugin.targets`: read, resolve, normalize, print | keep (folded into plugin-context.md, never asked) | the key is drafted |
| `ThemePreview` | small | `api/themes.ts`; — | a painted preview | keep | themes.md "painted previews" |
| `ThemesModel` | SHAPE | `api/themes.ts`; api/models  | `plugin.models.themes` (the key itself was added by the mocks) | keep | `<key>Model`; see drift note 3 |
| `StyleLayer` | small | `api/themes.ts`; — | a style layer node | keep | themes.md |
| `LooksModel` | SHAPE | `api/themes.ts`; api/models  | `plugin.models.looks` | keep | `<key>Model` |
| `RegistriesModel` | SHAPE | `api/themes.ts`; api/models  | `plugin.models.registries` | keep | `<key>Model` |
| `StructViewer` | SHAPE (the viewer object) | `api/viewer.ts`; — | what `createStructViewer` returns | keep | pairs with `StructPlugin`, `createStructPlugin` |

No earlier word of the author settles any of these names: `TargetInput`, `TargetReader`, `ManualClock`,
`manualClock`, `SceneComponent`, `PlaceContext` are in the designs only because the mocks were folded in
(`96ebb2c8e`); foundations' state.md left them "the author's to rename". The nearest decision is review C1 and the
phase-1 hand-off (`plugin.commands` is ui's `CommandManager`, no wrapper), taken at the drafts' review.
