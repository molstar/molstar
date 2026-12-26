/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// `@molstar/struct-plugin`: the headless plugin's public surface (plugin › The plugin, Names): the types, the minimal
// spec and its features, `createStructPlugin` and the stock values a host writes. The default spec and the optional
// features are `@molstar/struct-plugin/default`, apart so a minimal bundle never reaches them; `toLoci` is
// `@molstar/struct-plugin/loci`; the testing entry `@molstar/struct-plugin/testing`. The Node renderer's canvas host is
// `@molstar/engine-headless`'s (`/headless-canvas-host`), apart so a browser bundle never resolves the native modules.

export { defineCommands, PluginsOwn } from './commands/types.js';
export type { LoadsModel, PendingLoad } from './commands/loads.js';
export { loadSubject } from './load/subject.js';
export type { DescribeOptions } from './reporting/describe.js';
export { type ImportWords, importWords, setImportWords, typesAddress } from './reporting/import-words.js';
export type {
  RunScope,
  SceneDiff,
  StructCommand,
  StructCommandContext,
  PreparedRun,
  StructCommandReturn,
  StructModels,
  StructOrigin,
  StructResult,
  StructRunOptions,
} from './commands/types.js';
export type { CheckpointLevel } from './commands/checkpoint.js';
export type { RunGuard } from './commands/runner.js';
export type {
  ApiFn,
  ArgsOf,
  DryRunOf,
  ResultOf,
  RunRest,
  RunResult,
  StructApi,
  StructCommandId,
  StructCommandManager,
  StructCommandTable,
  StructDryRunTable,
  StructGroupScope,
} from './commands/table.js';
export type {
  StructValue,
  StructValueId,
  StructValues,
  StructValueWord,
  ValueChoice,
  ValueKind,
  ValueLimits,
  ValueOutcome,
  ValueSource,
  ValueStatus,
} from './values/types.js';
export type { StructValueFn } from './values/value.js';
export { registerStructIcons, type StructIconName, StructIcons } from './commands/icons.js';
export { addStructLabelWords, StructLabelWords } from './commands/label-words.js';
export {
  applyConfigPatch,
  type ConfigPatch,
  type CoreConfig,
  DefaultStructPluginConfig,
  type ExtensionConfigs,
  type StructPluginConfig,
  type StructPluginConfigPatch,
} from './config.js';
// the port `attachCanvas` takes, `@molstar/engine-headless`'s (a viewer reaches it through this package)
export type { CanvasHost, CanvasHostCreateOptions } from '@molstar/engine-headless/canvas-host';
export type {
  StructMediaPlayer,
  StructMediaPort,
  StructMediaSource,
  StructMediaState,
} from './engine/ports.js';
export type { CanvasStatus } from './engine/views.js';
export type { PendingWork, SettleOptions, SettleResult } from './engine/settle.js';
export { createStructPlugin, type StructPlugin, type StructPluginOptions, type StructView } from './plugin.js';
export { StructCodeCatalog } from './reporting/codes.js';
export { type CodedError, codedError, isCodedError, type StructCode } from './reporting/errors.js';
export type { LogAction, LogContext, StructIssue, StructLogEntry } from './reporting/log.js';
export type {
  CanvasEvent,
  ClickEvent,
  DragEvent,
  EventFilter,
  FrameEvent,
  HoverEvent,
  InteractionSurface,
  KeyEvent,
  StructEvents,
  StructOn,
} from './events/types.js';
export type { LabelFormat } from './events/config.js';
export { escapeHtml, type LabelContext, type LabelLine, type LabelProvider, lineText } from './models/hover-labels.js';
export type { HoverState, StructHoverModel } from './models/hover.js';
export type { HighlightChannel, HighlightMark, StructHighlightModel } from './models/highlight.js';
export type {
  NamedSelection,
  NodeSelected,
  SelectionEntry,
  SelectionSummary,
  StructSelectionModel,
} from './selection/model.js';
export type { PickedPlace, Place, PlaceComponent } from './selection/place.js';
export { LevelWords, noAtomsReason } from './selection/kind-words.js';
export { chainNames, inRow } from './selection/words.js';
export type {
  Address,
  Counts,
  Granularity,
  IndexRanges,
  NodeKind,
  NodeLevel,
  NodePart,
  ParticlesLevel,
  QueryLanguage,
  QueryLanguageEntry,
  ResolvedTarget,
  SelectionKind,
  SelectionLevels,
  ShapeLevel,
  Target,
  TargetInput,
  Around,
  MolQL,
  Where,
  TargetKeyword,
  TargetReader,
  VolumeLevel,
} from './selection/types.js';
export type {
  AddedWord,
  OwnedWord,
  RunWord,
  SelectWord,
  ValuesWord,
  ValueWord,
  Word,
  WordArg,
  WordResidue,
  WordRow,
  WordRunContext,
  WordRunFunction,
  WordValue,
} from './selection/added-words.js';
export {
  type BuiltInFeature,
  type FeatureDisposal,
  featureWithOptions,
  type LazyStructExtension,
  lazy,
  type StructExtension,
  type StructExtensionCommands,
  type StructExtensionContext,
  type StructFeature,
  type StructFeatureContext,
  type StructPluginSpec,
  type StructRunById,
} from './spec.js';
export type { BuiltInFeatureId, SequenceTrackProvider, StructAssetsContext, StructOverrides } from './spec.js';

// the minimal spec and its features (the default ones are `/default`'s)
export { MinimalStructPluginSpec } from './spec-minimal.js';
export { Camera, type SavedView } from './features/camera/index.js';
export { Canvas } from './features/canvas/index.js';
export { Component } from './features/component/index.js';
export { Core } from './features/core/index.js';
export type { ActiveTool, StructTool, ToolLevel, ToolRun } from './features/tools/tool.js';
export { Data, type DataOptions } from './features/data/index.js';
export { DataLoads } from './features/data-loads/index.js';
export { Export } from './features/export/index.js';
export { Look, type LookOptions } from './features/look/index.js';
export { LookParams, type LookValues } from './features/look/look-defaults.js';
export { Representation, type RepresentationOptions } from './features/representation/index.js';
export {
  type PickedAtoms,
  type PickedPart,
  Scene,
  type SceneNodeParams,
  type ScenePick,
  type ScenePickArgs,
} from './features/scene/index.js';
export { sceneDisplayLabels } from './models/scene-labels.js';
export { Security } from './features/security/index.js';
export { Settings } from './features/settings/index.js';
export { Structure } from './features/structure/index.js';
export type { StructurePropertyRow } from './features/structure/index.js';
export { Session } from './session/index.js';

// the stock values: the engine's entries `Data.with` and `Representation.with` take, the pure presets
export type { PluginRegistryEntry } from '@molstar/engine/spec';
export { Mmcif as MmcifFormat } from '@molstar/engine/state/formats/trajectory/mmcif';
export { BallAndStick as BallAndStickRepr } from '@molstar/engine/registry/structure/ball-and-stick';
export { Cartoon as CartoonRepr } from '@molstar/engine/registry/structure/cartoon';
export { Spacefill as SpacefillRepr } from '@molstar/engine/registry/structure/spacefill';
export {
  AtomicDetailPreset,
  type AutoRule,
  autoPreset,
  CommonPresetParams,
  CommonPresetParts,
  type CommonPresetValues,
  component,
  EmptyPreset,
  PolymerAndLigandPreset,
  PolymerCartoonPreset,
  type PresetResult,
  type PresetRun,
  PurePresets,
  repr,
  type StructPreset,
  type StructureFacts,
} from './features/look/presets.js';

// the names a host's parts write: behaviors, scene and session kinds, v5 translators, ports, formats
export type {
  BehaviorId,
  BehaviorInfo,
  BehaviorOverride,
  BehaviorParams,
  BehaviorTrigger,
  Bindings,
  EventOf,
  KeyTable,
  StructBehavior,
  StructBehaviorContext,
  StructBehaviorParamsContext,
  StructBehaviors,
  StructBehaviorTable,
  StructEventKind,
  StructEventTable,
} from './behaviors/types.js';
export type {
  CellView,
  Ref,
  SceneKind,
  SceneModel,
  SceneNode,
  SceneNodeKind,
  ScenePart,
  SceneSaccharide,
  SnfgShape,
} from './models/scene-types.js';
export type {
  SavedFile,
  SessionKind,
  SessionLevel,
  SessionNode,
  SessionOpenReport,
  V5Cell,
  V5Translator,
  V5TranslatorContext,
} from './session/types.js';
export type { SessionModel } from './session/index.js';
export type { SessionSummary } from './session/summary.js';
export {
  type AssetManagerProvider,
  type AssetReadSeam,
  bytesFileSink,
  type ClockStepper,
  type HoldableClock,
  memoryStorage,
  type StructClock,
  type StructFile,
  type StructFileSink,
  type StructStorage,
} from './engine/ports.js';
export type { LoadAction, LoadEvent, LoadMvsResult, LoadResult, StructFormat } from './load/types.js';
export type { HostSecurityDefaults, StructSecurityPolicy } from './security/policy.js';
export type { ExportPlan, ImageRequest, ImageResult, ImageSizePreset } from './features/export/plan.js';
export type { LinkCommand } from './features/snapshots/links.js';
