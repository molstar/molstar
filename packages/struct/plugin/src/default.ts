/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `@molstar/struct-plugin/default` (plugin › The plugin, Names): the default spec and every built-in feature, the
// optional ones only here. Apart from the root so a host that composes the minimal spec never reaches the optional
// features and the code their lazy chunks share (plugin › Composition, Built-in features).

export { DefaultStructPluginSpec } from './spec-default.js';
export { Audio } from './features/audio/index.js';
export { Camera } from './features/camera/index.js';
export { Canvas } from './features/canvas/index.js';
export { Clipping } from './features/clipping/index.js';
export type {
  ClippableInfo,
  ClipSettings,
  ClipSettingsPatch,
  CutDrawing,
  CutField,
  CutInfo,
  CutParams,
} from './features/clipping/index.js';
export type { CutShape } from './features/clipping/cuts.js';
export { Component } from './features/component/index.js';
export { Core } from './features/core/index.js';
export { DataLoads } from './features/data-loads/index.js';
export { Data } from './features/data/index.js';
export { Export } from './features/export/index.js';
export { ExportFiles, type ModelsArgs } from './features/export/files.js';
export { Focus } from './features/focus/index.js';
export { Hover } from './features/hover/index.js';
export { Keys } from './features/keys/index.js';
export { Look } from './features/look/index.js';
export { LookMenu } from './features/look/menu.js';
export { Measurement } from './features/measurement/index.js';
// Move is in the default list (its runs and handles load as their own chunks)
export { Move } from './features/move/index.js';
export type { MoveInfo, MoveKind, MovePlacement, MovePose } from './features/move/index.js';
export { Mvs } from './features/mvs/index.js';
export { Particles } from './features/particles/index.js';
export { Representation } from './features/representation/index.js';
export { Scene } from './features/scene/index.js';
export { Security } from './features/security/index.js';
export { Selection } from './features/selection/index.js';
export { Tools } from './features/tools/index.js';
export { Sequence } from './features/sequence/index.js';
export { Settings } from './features/settings/index.js';
export { Shape } from './features/shape/index.js';
export { Snapshots } from './features/snapshots/index.js';
export {
  type StateApplicable,
  type StateNode,
  type StateNodeInfo,
  type StateParams,
  StateTree,
} from './features/state-tree/index.js';
export { Structure } from './features/structure/index.js';
export { Superposition } from './features/superposition/index.js';
export {
  type Periodic,
  type PlaybackDirection,
  type PlaybackMode,
  type PlaybackOptions,
  type PlaybackTiming,
  playbackOptionParams,
  Trajectory,
  type TrajectoryFrame,
  type TrajectoryFrames,
  type TrajectoryState,
} from './features/trajectory/index.js';
export { Volume } from './features/volume/index.js';
export { QueryLanguages } from './selection/languages.js';
export { Session } from './session/index.js';
// the optional features' types, apart from the root: their `declare module` rows promise models and commands a
// minimal plugin lacks
export type { AudioModel, AudioPlayState } from './features/audio/index.js';
export type { FocusEntries, FocusOptions, StructFocusModel } from './features/focus/index.js';
export type { FocusEntry, FocusEntryKind } from './features/focus/entries.js';
export type {
  StreamingChannel,
  StreamingState,
  VolumeInfo,
  VolumeLevelInfo,
  VolumeReprType,
} from './features/volume/index.js';
export type { DensityField, DensityStreams } from './features/volume/density.js';
export type {
  ParticleListForms,
  ParticleListInfo,
  ParticleRepresentationInfo,
  ParticleReprType,
  ParticleTargetInfo,
  ParticleTargetSource,
} from './features/particles/index.js';
export type {
  MeasureKind,
  MeasurePoint,
  MeasureStyle,
  MeasurementInfo,
  MeasureTool,
} from './features/measurement/index.js';
export {
  type PresetPreview,
  PresetModes,
  type QuickStyleId,
  QuickStyles,
  type StructLookMenuModel,
  type ThemeLegend,
  type WiggleMode,
} from './features/look/menu.js';
export {
  type BandKind,
  BandKindLabels,
  BandKindList,
  BandKinds,
  BandTracks,
  bandKinds,
  DefaultKinds,
  type LoadSvsArgs,
  type SequenceBand,
  type SequenceChain,
  type SequenceChains,
  type SequenceStyle,
  type StructSequenceModel,
} from './features/sequence/index.js';
export type { SnapshotEvent, SnapshotStep } from './features/snapshots/index.js';
export { type LinkContext, type LinkReading, readLink } from './features/snapshots/links.js';
