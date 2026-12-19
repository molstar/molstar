/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The command layer (`_spec/README.md`): DOM-free. Named re-exports only (no `export *`: the cycle rule).

export { type BrowseHost, type CommandBrowse, CommandBrowser } from './browse.js';
export { type KeyContext, KeyContexts } from './contexts.js';
export { type EscapeLadder, type EscapeLadderOptions, type EscapeRung, escapeLadder } from './escape.js';
export { CommandInvocation } from './invocation.js';
export { type FieldControl, InvocationModel } from './invocation-model.js';
export type { InvocationError, InvocationInit, InvocationState, InvocationStatus } from './invocation-state.js';
export { type CommandItem, type CommandItemOptions, commandItem, commandItems } from './items.js';
export {
  chordFromEvent,
  chordId,
  chordKeys,
  ariaKeyShortcut,
  chordMatches,
  fieldKeepsChord,
  formatChord,
  isMac,
  isSymbolKey,
  KeyPlatform,
  type KeyEventLike,
  parseChord,
} from './keys.js';
export {
  DefaultKeysLabels,
  type InputBinding,
  type InputBindingGroup,
  type InputBindingTable,
  type KeyArea,
  type KeyEdits,
  type KeyInContext,
  type KeysLabels,
  KeysModel,
  type KeysModelOptions,
  keymapEdits,
  keySearchText,
  type RecordMode,
  ReservedChords,
} from './keys-model.js';
export {
  contextOf,
  type KeyConflict,
  KeyIndex,
  type KeyShadow,
  Keymap,
  type KeymapLayers,
  type KeymapOptions,
  ScopeAttribute,
  scopeOf,
} from './keymap.js';
export {
  type CommandManagerOptions,
  CommandManager,
  type CommandRun,
  type OpenResult,
} from './manager.js';
export { checkFormat, withControl } from './format.js';
export type { GroupOptions, GroupRun, GroupScope } from './group.js';
export { fuzzyScore, matchPositions, rankBy } from './match.js';
export { aliases, type CommandMatch, type CommandQuery } from './query.js';
export {
  type CommandRuns,
  type CommandStub,
  type LazyRunFailure,
  type LazyRunsOptions,
  lazyRuns,
} from './lazy-runs.js';
export { type LazyCommands, type LazyRegistration } from './registry.js';
export type {
  ChangedOption,
  FieldChoice,
  FieldChoices,
  FieldRange,
  InvocationOptions,
  SentenceField,
} from './sentence.js';
export type {
  AssistRequest,
  AssistResult,
  CommandArgs,
  CommandAssistant,
  CommandDefinition,
  CommandEffect,
  CommandFieldHint,
  CommandFormat,
  CommandFormats,
  CommandGroup,
  CommandGroupHooks,
  CommandMenuItem,
  CommandMenuPrefix,
  CommandOutcome,
  CommandPreset,
  CommandRefusal,
  CommandResult,
  CommandValue,
  CommandValues,
  FormatCheck,
  FormatCompletion,
  FormatControl,
  KeyBindings,
  KeyChord,
  KeymapStore,
  PreviewSink,
  RecentsStore,
  CommandRunOptions,
  RunOutcome,
  SharedArgument,
} from './types.js';
