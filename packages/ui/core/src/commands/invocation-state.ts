/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// An invocation's state and how it is made (commands §3.1).

import type { ReadonlyState } from '@molstar/core/reactive';
import type { CommandParams, Fields, ParamReader } from './fields.js';
import type { FormFieldView } from './flat-fields.js';
import type {
  CommandArgs,
  CommandAssistant,
  CommandDefinition,
  CommandFormats,
  CommandOutcome,
  CommandResult,
  CommandRunOptions,
  CommandValues,
  PreviewSink,
} from './types.js';

export type InvocationStatus = 'editing' | 'resolving' | 'running' | 'cancelling' | 'done' | 'closed';

export interface InvocationError {
  /** The field it is about, if one. */
  field?: string;
  message: string;
  hint?: string;
  /** `not-found`: the text reads but names nothing there is (a format's `notFound`); else it is invalid or failed. */
  kind?: 'not-found';
}

export interface InvocationState {
  status: InvocationStatus;
  /** What the command takes now (it follows the fields that reshape it). */
  takes: Fields;
  /** The same, as its `params` gave it: what the app's own form draws. */
  params: CommandParams;
  /** The sentence's fields, in order. */
  fields: readonly FormFieldView[];
  /** The params the sentence does not hold (its options), in order. */
  formOnly: readonly string[];
  /** The run action's label: "Apply". */
  action: string;
  /** The sentence's values set. */
  values: CommandValues;
  /** The options set (form-only and hidden params): what a run gets over their defaults. */
  optionValues: Readonly<Record<string, unknown>>;
  /** The formats' second controls picked, by field (commands §2.2). */
  controls: Readonly<Record<string, string>>;
  /** The field being typed into. */
  field?: string;
  /** What is typed into it (not yet a value). */
  text: string;
  /** The highlighted choice (`choices.items`); -1 for none. */
  pick: number;
  /** Fields whose values the assistant proposed and nobody has touched since. */
  proposed: readonly string[];
  /** Required fields still empty. */
  missing: readonly string[];
  error?: InvocationError;
  /** The typed text is not this field's grammar, and an assistant could read it. */
  canAssist: boolean;
  /** What the assistant said about its proposal. */
  note?: string;
  /** Words the assistant could not express as this command. */
  escalated?: string;
  /** The command cannot run now (its `when`). */
  blocked?: string;
  result?: CommandResult;
}

export interface InvocationInit<Ctx> {
  command: CommandDefinition<Ctx>;
  context: ReadonlyState<Ctx>;
  formats: CommandFormats<Ctx>;
  preview?: PreviewSink;
  assistant?: CommandAssistant<Ctx>;
  /** Text typed after the command's alias: "lines red". */
  tail?: string;
  /** Values offered to it, taken where they fit (its groups' shared ones, the menu's), over its defaults (commands §2.5). */
  offered?: CommandArgs;
  /** Values meant for it, over those (a preset's, a button's). */
  given?: CommandArgs;
  /** Reads what the command's `params` gives that is no field (commands §2.7). */
  readParam?: ParamReader;
  /** What in the context the preview reads; compared item by item. */
  previewDeps?: (ctx: Ctx) => readonly unknown[];
  /**
   * The run started (its effect may land from now on). A promise returned is its turn in the lane (commands §4.7): the
   * command runs once it resolves; it rejects when `signal` aborts first.
   */
  onRun?: (signal: AbortSignal) => void | Promise<void>;
  /** Its values are whole: true when the manager runs it as any run instead (commands §4.7), and it is closed. */
  handOver?: () => boolean;
  /** What its `run` gets as its options (commands §4.6): the manager's `onProgress`. */
  runOptions?: CommandRunOptions;
  /** How it ended: once per started run, and for an answer from the assistant. */
  onSettled?: (outcome: CommandOutcome<Ctx>) => void;
}
