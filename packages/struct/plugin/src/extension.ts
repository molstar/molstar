/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `@molstar/struct-plugin/extension` (plugin › Names): what an extension's loaded part uses beyond the root: the engine
// it is given (`StructExtension.engine`), the scene's cells edited through the plugin, the looks. Its stub imports the
// root alone, so the start carries none of this.

export type { ExtensionLoadResult, StructEngineContext } from './extensions/types.js';
export { LoadedStructure } from './commands/adapter.js';
export { unrecorded } from './commands/types.js';
export { decoratedParent } from './engine/decorators.js';
export { propertiesNodeOf } from './engine/properties-nodes.js';
export { engineLook, markTonesOf } from './features/canvas/look.js';
export type { BackgroundStyle } from './features/canvas/model.js';
export { ensureLookNames } from './features/look/index.js';
export { EngineColorThemeNames } from './features/look/choices.js';
export { hasConfidenceScore } from './models/look-facts.js';
export type { StructSceneModel } from './models/scene.js';
export {
  currentDefinition,
  optional,
  setCellVisible,
  setParamPath,
  updateCellParams,
} from './models/scene-edit.js';
export type { SceneFacts } from './models/scene-types.js';
export type { RegisteredFormat } from './load/types.js';
export {
  changesSince,
  isSameScene,
  type CellChange,
  putBack,
  markScene,
  returnToMark,
  type SceneChanges,
  type SceneMark,
} from './load/tree-changes.js';
export { keysOf, mayHoldPassword, plainUrls, withoutPassword, withoutPasswords } from './session/addresses.js';
export { stoppedBy } from './security/stopped-by.js';
export { rmsdWords } from './features/superposition/words.js';
export { documentNodeOf, documentOrder, movedBy, placeOfStructure } from './load/document-nodes.js';
export {
  atomsInWords,
  componentInWords,
  type ComponentWords,
  type DrawnWords,
  isTransparent,
  labelsInWords,
  levelInWords,
  measurementsInWords,
  primitivesInWords,
  primitivesShape,
  structureNames,
} from './load/scene-words.js';
export { nameInWords, oneLine, redactText } from './security/text.js';
export { type DescribeOptions, headOf, problemLine, readAsked, sceneLines } from './reporting/describe.js';
export { type Area, type AreaEntry, whatThereIs } from './reporting/can.js';
export { type EntryFileAddress, entryFile, entryMissing, structureOfNode } from './load/entry-file.js';
export { accessionOf, entryOf } from './load/entry-ids.js';
export { entryLocation } from './load/entries.js';
export { type HeldFiles, holdFiles } from './load/hold.js';
export type { StructTargetReader } from './selection/reader.js';
export { whereTarget, type WhereReading } from './selection/where.js';
export { expressionProblem } from './selection/molscript.js';
export { placeAddress, readPlace, residueSpans } from './selection/place.js';
export { type AtomRow, atomRows, type ResidueRow, residueRows } from './selection/rows.js';
export { isCopy } from './selection/words.js';
export { binnedColor, categoryColor, continuousColor, type TrackColor } from './features/sequence/track-colors.js';
export { trackProperty } from './features/sequence/track-property.js';
export type { SequenceTrackContext, SequenceTrackLayer, SequenceTrackProvider } from './spec.js';
