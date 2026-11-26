/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `@molstar/struct-plugin`: the headless plugin's public surface (plugin › The plugin). The testing entry is
// `@molstar/struct-plugin/testing`; the Node renderer's canvas host `@molstar/struct-plugin/engine/canvas-host`
// (`headlessCanvasHost`), apart so a browser bundle never resolves the native modules.

export { defineCommands } from './commands/types.js';
export type {
  RunScope,
  SceneDiff,
  StructCommand,
  StructCommandContext,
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
export {
  applyConfigPatch,
  type ConfigPatch,
  type CoreConfig,
  DefaultStructPluginConfig,
  type StructPluginConfig,
  type StructPluginConfigPatch,
} from './config.js';
export type { CanvasHost } from './engine/canvas-host.js';
export type {
  StructMediaPlayer,
  StructMediaPort,
  StructMediaSource,
  StructMediaState,
} from './engine/ports.js';
export type { AudioModel, AudioPlayState } from './features/audio/index.js';
export type { PendingWork, SettleOptions, SettleResult } from './engine/settle.js';
export { createStructPlugin, type StructPlugin, type StructPluginOptions, type StructView } from './plugin.js';
export { StructCodeCatalog } from './reporting/codes.js';
export { type CodedError, codedError, isCodedError, type StructCode } from './reporting/errors.js';
export type { LogAction, LogContext, StructIssue, StructLogEntry } from './reporting/log.js';
export type { FocusOptions, StructFocusModel } from './features/focus/index.js';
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
export type { NamedSelection, SelectionEntry, StructSelectionModel } from './selection/model.js';
export type {
  Address,
  Counts,
  Granularity,
  QueryLanguage,
  QueryLanguageEntry,
  ResolvedTarget,
  Target,
  TargetInput,
  TargetKeyword,
  TargetReader,
} from './selection/types.js';
export {
  type BuiltInFeature,
  type FeatureDisposal,
  featureWithOptions,
  type LazyStructExtension,
  lazy,
  type StructExtension,
  type StructExtensionContext,
  type StructFeature,
  type StructFeatureContext,
  type StructPluginSpec,
} from './spec.js';
export {
  Core,
  DefaultStructPluginSpec,
  Focus,
  Hover,
  Measurement,
  MinimalStructPluginSpec,
  QueryLanguages,
  Selection,
  Sequence,
} from './spec-default.js';
export type { LoadSvsArgs, StructSequenceModel } from './features/sequence/index.js';
