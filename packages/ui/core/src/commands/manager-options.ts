/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What an app composes a command manager with (commands §4): its context, its ports, and what it does around a run.

import type { ReadonlyState } from '@molstar/core/reactive';
import type { ParamReader } from './fields.js';
import type { KeymapOptions } from './keymap.js';
import type {
  CommandArgs,
  CommandAssistant,
  CommandDefinition,
  CommandFormats,
  CommandGroupHooks,
  CommandRunOptions,
  PreviewSink,
  RecentsStore,
  RunOutcome,
} from './types.js';

export interface CommandManagerOptions<Ctx> {
  /** What commands see: the app, the selection, the focused view… */
  context: ReadonlyState<Ctx>;
  /** The app's named input types (commands §2.2). None: a field that names one is plain text. */
  formats?: CommandFormats<Ctx>;
  /**
   * Reads what a command's `params` gives that is no field (commands §2.7): `paramField` of `forms/param-fields` for
   * core's `ParamDefinition`. None: commands say what they take as fields.
   */
  readParam?: ParamReader;
  preview?: PreviewSink;
  assistant?: CommandAssistant<Ctx>;
  recents?: RecentsStore;
  /** How many recent commands are kept (default 5). */
  maxRecents?: number;
  /**
   * What in the context previews read: an open invocation's preview is drawn again when one of them changes
   * (`Object.is`, item by item). Without it, every change of the context draws it again.
   */
  previewDeps?: (ctx: Ctx) => readonly unknown[];
  /**
   * The app's words for an id nothing is registered under ("the feature Focus brings it"; commands §4.6): asked for when
   * a run or a load names one, never at the start. None, or nothing given: the nearest id there is.
   */
  unknown?(id: string): Promise<string | undefined>;
  /** The app's keys and the store of the person's remaps (commands §6.3). */
  keymap?: KeymapOptions;
  /** Ms a highlighted row stays before it is previewed and counted (`browse`, default 80). */
  browseDelay?: number;
  /** A group's checkpoint when its call gives none (commands §4.6, `group`): the host's history; read at each call. */
  groupHooks?: CommandGroupHooks;
  /**
   * A gesture's step ends (commands §4.6, `endGesture`): the host's history closes the step its runs with that gesture
   * joined; `discard`: they were put back (a cancelled drag), no step.
   */
  endGesture?(gesture: string, options: { readonly discard: boolean }): void;
  /**
   * Resolves once what shows now is painted (commands §4.7): what a press shows is seen before its lane run starts, which
   * may hold the page. A page's is `pagePainted` (`dom/painted`). None, or nothing given: no run waits (Node, a hidden
   * tab). It must end: the lane waits for it.
   */
  painted?(): Promise<void> | undefined;
  /**
   * What the host does for a run before it waits for the lane (commands §4.7): a file read, a wait for another run.
   * Asked of every run, however it was started, but a group's or a dry one; nothing: the run goes on at once.
   */
  ahead?(run: RunAhead<Ctx>): AheadOf | undefined;
  /** Whether something named in `given` is not there yet and on its way: a command whose part loads is not refused for it. */
  awaited?(command: CommandDefinition<Ctx>, given: CommandArgs, options: CommandRunOptions): boolean;
}

/** A run about to start (`CommandManagerOptions.ahead`). */
export interface RunAhead<Ctx> {
  readonly command: CommandDefinition<Ctx>;
  /** Its arguments as given: before the command's defaults and formats. */
  readonly given: CommandArgs;
  readonly options: CommandRunOptions;
  /** Its arguments whole, checked; none when it is refused as it stands. Made when asked for. */
  prepare(): CommandArgs | undefined;
}

/** What a host does before a run waits for the lane, and after it. */
export interface AheadOf {
  /**
   * What it gives is added to the run's options; a throw refuses the run. `signal`: the run was stopped; `cancel` stops
   * it, as `CommandManager.cancel` does, until it is over.
   */
  start(signal: AbortSignal, cancel: () => void): Promise<object | undefined>;
  /**
   * After the run: options run it once more (`MaxRuns` in all). Stopped meanwhile, it ends once what the run did is
   * taken back, then the run is answered as stopped; one that does not end is given up (`StopMs`).
   */
  again?(signal: AbortSignal, cancel: () => void): Promise<object | undefined>;
  /** The run is over, with what came of it. */
  ended(outcome: RunOutcome): void;
}

/** The options as the manager's parts read them: with formats, if none. */
export type ManagerOptions<Ctx> = CommandManagerOptions<Ctx> & { readonly formats: CommandFormats<Ctx> };
