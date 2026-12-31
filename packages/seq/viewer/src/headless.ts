/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @molstar/seq-viewer/headless (_spec/composition.md "Composition", Headless entry): what a host with no view of Seq*'s
// composes a viewer from (a structure plugin keeping the sequence model, its link and its history headless): the viewer
// made with no target, the spec model, the ports' types, the host link and the structure link on it, the core's
// entries a headless spec lists (the seq runtime, the render registry), the viewer's config items, the spec builder and
// the archive reader. Never a view: no mount, no canvas backend, no overlay, no default spec (it lists the UI's parts).

export { createSeqViewer, SeqViewer, type ViewerCommand } from './viewer.js';
export type { BehaviorProvider, SeqViewerBehavior, SeqViewerSpec } from './viewer-spec.js';
export type {
  EditContext,
  EditOrigin,
  EditRunOptions,
  EditStep,
  SeqAnimationPort,
  SeqHistory,
  SeqHistoryParticipant,
  SeqHistoryPort,
  SpecCommit,
} from './ports/index.js';
export {
  AddressingProvider,
  EditingProvider,
  HoverProvider,
  NavigateProvider,
  SelectProvider,
} from './behaviors/providers.js';
export { GroupsProvider } from './behaviors/groups.js';
export {
  type ChannelLook,
  type HostMap,
  type HostSide,
  type LinkHostOptions,
  linkHost,
} from './link-host.js';
export {
  type LinkDirection,
  type LinkStructureOptions,
  linkStructure,
  type StructureBinding,
  type StructureSide,
  type StructureTarget,
  type SyncLimits,
} from './link-structure.js';
export { DefaultSyncLimits, type StructureFacts, structureFacts, type UnitFacts } from '@molstar/seq-core/structure';
export { isEmptyLocation, type Location, location, locationsEqual } from '@molstar/seq-core/query';
export { checkSeqSpec, createSeqSpec } from '@molstar/seq-core/lang';
// the letters and their tracks' list, and every built-in's: what it leaves out is a part (`parts/`)
export { LettersRegistry } from './letters-registry.js';
export { BuiltInRenderRegistry } from '@molstar/seq-core/context/default';
export { SeqCoreConfig, type SeqExtension } from '@molstar/seq-core/context';
export { residueClassOf } from '@molstar/seq-core/theme';
export { plainCell, shownNumberAt, type TrackCell, type TrackReading, type ValueCell } from './track-reading.js';
export { viewerItem } from './config.js';
export { MotionPart } from './story.js';
export type { PickModifiers } from './models/selection.js';
// a patch of a spec a host applies itself (its description with the edits it keeps), checked as the spec model checks one
export { SeqPatchOptions } from './models/spec.js';
export type { RenderConfigOverrides } from '@molstar/seq-core/render';
export { type Archive, archiveReader, readArchive, SeqRuntime } from '@molstar/seq-core/data';
