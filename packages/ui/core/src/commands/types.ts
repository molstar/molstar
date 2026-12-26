/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a command is and the ports the layer reads through (commands §2). DOM-free.

import type { ReadonlyState } from '@molstar/core/reactive';
import type { KeyChord } from '../keys/keys.js';
import type { OwnAction } from '../components/action/action.js';
import type { IconName } from '../components/icon/icon.js';
import type { CommandParams, Fields } from './fields.js';
import type { FieldHint, FieldValue, FieldValues } from './flat-fields.js';

/** A command's inline argument values by param name; primitive, as inline fields hold them. */
export type CommandValue = FieldValue;
export type CommandValues = FieldValues;
/** What a run gets: the inline values, the options set, and the params' defaults for the rest. */
export type CommandArgs = Readonly<Record<string, unknown>>;

/** What a command reports when it ran. */
export interface CommandResult {
  /** One line for the person: what happened. */
  message?: string;
  /** More text (an answer, a detail). */
  detail?: string;
  /** The equivalent operation, in mono, when there is one. */
  ops?: string;
  /** It changed something Undo can take back. */
  undoable?: boolean;
  /**
   * Whether it changed anything (commands §4.6): `false` is never a history step; absent, the command does not say. A
   * group's is true when any inner run's was.
   */
  changed?: boolean;
  /** Anything else for the host. */
  data?: unknown;
}

/**
 * What happened to a person's run (commands §4.10): one event per run, however it was started, never replayed. A run of
 * a host or a script tells its caller only. `blocked`: it could not run now; `failed`: it ran and failed, or its values
 * did not fit (`code` says which).
 */
export type CommandOutcome<Ctx> =
  | { kind: 'done'; command: CommandDefinition<Ctx>; result: CommandResult }
  | {
      kind: 'failed';
      command: CommandDefinition<Ctx>;
      message: string;
      /** Refused before it ran, with the outcome's code (`failed`: its part did not load); absent: it ran. */
      code?: 'invalid' | 'not-found' | 'failed';
      /** What it was asked from (the open sentence) shows the error itself. */
      open?: boolean;
    }
  | { kind: 'cancelled'; command: CommandDefinition<Ctx> }
  | {
      kind: 'blocked';
      command: CommandDefinition<Ctx>;
      message: string;
      /** What it was asked from (the menu's row, a button) says why itself. */
      open?: boolean;
    };

/**
 * What a run may change (commands §2.4): decides concurrency. `view`, `transient` and `read` runs go beside the rest;
 * `commit` and `output` runs take the lane in order; a `history` run is refused while the lane is busy.
 */
export type CommandEffect = 'commit' | 'view' | 'transient' | 'read' | 'output' | 'history';

/**
 * How a host or a test runs a command without an invocation (commands §4.6); the command gets them as `run`'s fourth
 * argument, its `signal` the run's own and its `onProgress` the manager's.
 */
export interface CommandRunOptions {
  /** The caller's cancellation: a run aborted before its effect lands ends `aborted`. */
  signal?: AbortSignal;
  /** What would change, changing nothing: the command's `dryRun`, beside every other run. */
  dryRun?: boolean;
  /**
   * Who asked: `person` for one a person made (the menu's, a key's and a button's runs have it; a view's own `run`
   * gives it), whose outcome is told to `outcomes` (commands §4.10); any other name (a link, a script) or none: its
   * caller's only. The command reads it too.
   */
  origin?: string;
  /** A person's run nobody waits on (a view's preview): not told to `outcomes`, and no part shows it as working. */
  quiet?: boolean;
  /** The gesture the run is part of (a slider drag): a host makes runs with the same gesture one history step. */
  gesture?: string;
  /**
   * A host's run scope, carried as `origin` is (what its reads are judged in, a chain's depth); the manager never reads
   * it. A group's runs take the group's unless they give their own.
   */
  scope?: Readonly<Record<string, unknown>>;
  /** A long run's progress, from the command: the manager writes it to the run's `progress` in `runs`, then calls this. */
  onProgress?(p: { current: number; max: number; label?: string }): void;
  /**
   * Set by the manager, never by a caller: the signal the caller gave, when the command runs under the manager's own
   * (`signal`). A run made inside another passes that run's signal: a host finds the run it is part of by it.
   */
  callerSignal?: AbortSignal;
}

/**
 * A group's checkpoint (commands §4.6, `group`): the host's, as ui has no history. `begin` before the group's `fn`,
 * `commit` when it resolved and every inner run succeeded (one step), `rollback` otherwise (restore).
 */
export interface CommandGroupHooks {
  /**
   * `options.origin`: the group's own origin, else its caller's (who asked for the group, for the host's checkpoint);
   * `options.scope`: the group's scope, the one its runs carry.
   */
  begin(label: string, options?: { origin?: string; scope?: Readonly<Record<string, unknown>> }): void | Promise<void>;
  commit(): void | Promise<void>;
  rollback(): void | Promise<void>;
}

/**
 * How a `run` call ended (commands §4.6), never thrown. `not-found`: no such command, or a field's format read the text
 * but it names nothing (`field`); `invalid`: the args do not fit the params (`field`, `allowed`
 * name what does), a format or `check` refused them, or the command has no dry run; `blocked`: its `when`, or the lane
 * (a `history` run while it is busy); `aborted`: the signal, before the effect landed. The shape is the one a host's
 * typed results share (`ok`, `value`, `code`, `message`, `hint`, `field`), so a host layer passes it through.
 */
export type RunOutcome<T = unknown> =
  | {
      ok: true;
      /** What the run returned for a program (its result's `data`), or a dry run's value. */
      value?: T;
      /** Its result's line for the person. */
      message?: string;
      /** What the run returned (`{}` for a dry run). */
      result: CommandResult;
    }
  | {
      ok: false;
      code: RunErrorCode;
      message: string;
      /** What to do about it (a format's hint). */
      hint?: string;
      /** The specific code a failing run threw with (an error's `code`), and its `data`. */
      detail?: { code: string; data?: unknown };
      /** The param it is about. */
      field?: string;
      /** What the param, or the params, take: keys, options, or a range ("0–10"). */
      allowed?: readonly string[];
    };

export type RunErrorCode = 'not-found' | 'invalid' | 'blocked' | 'aborted' | 'failed';

/**
 * Why a command cannot run, for a person and a program (commands §2): `when` and `check` may answer it instead of a
 * string. `message` is shown; `field` (a check's) names the param; `code` (stable, namespaced) and `data` reach a host as the outcome's `detail`.
 */
export interface CommandRefusal {
  message: string;
  code: string;
  /** What to do about it. */
  hint?: string;
  data?: unknown;
  /** The param it is about: a `check`'s outcome (`invalid`) and the invocation's form name it (`field`). */
  field?: string;
}

/** How a param reads inline (commands §2.2): a before-word and a format, and for a number the values it offers. */
export interface CommandFieldHint extends FieldHint {
  /** A number's ready values, listed while the field is active: a value, or [value, label]. */
  presets?: readonly (number | readonly [value: number, label: string])[];
}

export interface CommandDefinition<Ctx> {
  id: string;
  title: string;
  category: string;
  /** Shown before the title in the command menu and on buttons that run it. */
  icon?: IconName;
  /** A picture for its row in place of the icon (a URL: a painted preset); commands §5.1. */
  thumbnail?: string;
  /** What it does, in a sentence: its row's meta while it has nothing else to say, and its tooltip (commands §5.1). */
  description?: string;
  /**
   * The group it sits in, by id (`select.expression`), for browsing: the menu opens groups like folders and shows a
   * command's path in search results. Top level without one; a search finds it either way.
   */
  group?: string;
  /**
   * Position among its group's commands when browsing (lower first; registration order otherwise): a group's everyday
   * rows (quick styles, presets) before its advanced ones, whenever each was registered (commands §2.3).
   */
  order?: number;
  /**
   * `false`: the command menu never lists it, browsing, searching, suggested or recent (commands §4.3); its key, `open`,
   * `run` and the lists of keys are as any command's. For a command of a key or a button that reads as nothing in a list.
   */
  listed?: boolean;
  /**
   * Other names it is found by (commands §4.3): a search matches them a little below its title ("fetch", "load" find
   * Download sample), and one followed by more words starts it with them ("show as" in "show as lines"; the longest
   * that fits wins).
   */
  alias?: string | readonly string[];
  /**
   * How much it matters now (commands §4.3), read from the context (loading while nothing is loaded). Above 0, it is
   * suggested first while browsing the top; a search ranks equal matches by it. None, `undefined` or a throw: 0.
   */
  priority?(ctx: Ctx): number | undefined;
  /** Its default key; the app's and the person's keymap may replace it (commands §6). */
  shortcut?: KeyChord;
  /**
   * Where its shortcut works (commands §6.2): `global` (the default: anywhere) or a scope id (`canvas`, `panel:<id>`, …)
   * that an element around the focus names with `data-msui-scope`. Inside its scope it wins over a global command.
   */
  scope?: string;
  /**
   * The key context its shortcut works in (commands §6.2): only while the app has that context entered
   * (`manager.contexts.enter`), before the global commands on its key, the last entered context first.
   */
  context?: string;
  /**
   * Where its key cannot run (its `when` refuses), the next command on the key takes it (commands §6.2); default off:
   * a context's command that cannot run refuses the key (a chord taken, `blocked`; a plain key left).
   */
  yields?: boolean;
  /**
   * Its key held runs it at each repeated keydown (a step, a nudge; commands §6.1), one run at a time: a repeat while its
   * key's run before is in flight is dropped. Default off: a held key runs once. Not for a command that asks, whose key
   * opens its form.
   */
  repeats?: boolean;
  /**
   * Can it run now? A string says why not; the command stays listed, greyed. `{ message, code, data? }` says why for a
   * program too: the menu shows `message`, a host's run is `blocked` with `detail` `{ code, data }` (commands §4.6).
   * `given`: the values it would run with, as far as they are set (the item a menu was opened for), when it matters
   * which; none are given for a key.
   */
  when?(ctx: Ctx, given?: CommandArgs): true | string | CommandRefusal;
  /** What its `when` reads besides the context: a button that shows the command asks `when` again as it changes. */
  whenChanged?: ReadonlyState<unknown>;
  /**
   * Whether what these values name is there (a view the app has): false, an action that names the command with them is
   * none, so nothing is drawn for it (commands §7); asked again with `whenChanged`. None: it always is.
   */
  offers?(given: CommandArgs, ctx: Ctx): boolean;
  /**
   * A toggle's state now, for the values it would run with: the menu checks its row, a button is pressed, a program
   * reads it (commands §2.6). A state where it lives in one (not made at each call), so what shows it follows it; a
   * plain value is read again when the context changes, and only then. Undefined, or none: it has no state.
   */
  on?(ctx: Ctx, given?: CommandArgs): ReadonlyState<boolean | undefined> | boolean | undefined;
  /**
   * Set on a stub while the part the command comes from is not loaded, gone once it is (commands §4.2.1): loads it, or
   * rejects saying why. Every way in waits for it, then goes on with the whole command. A stub without `params` does not
   * say what it takes: it is loaded before it is opened, so it asks as any.
   */
  load?(): Promise<unknown>;
  /**
   * What it takes (commands §2.1), as fields or as what the manager's `readParam` reads (§2.7): the menu asks for them unless `ask` says not to. Text, string selects,
   * booleans and numbers read inline as a sentence; the rest are its options (commands §3.4). They may follow the
   * values: see `reshapes`.
   */
  params?(ctx: Ctx, values: CommandValues): CommandParams;
  /**
   * `false`: picked, it runs at once with its defaults and the values it is given, though it has `params` (commands
   * §2.1): what it takes is said for a button, a script and a catalogue, and the menu does not ask. Default: it asks.
   */
  ask?: boolean;
  /** How params read inline: before-words, formats and a number's presets, by param name. */
  fields?: Readonly<Record<string, CommandFieldHint>>;
  /**
   * The few params a person sets (commands §2.2): the sentence holds these (and every required one), the rest are its
   * Options. Absent: every param that reads inline is in the sentence.
   */
  primary?: readonly string[];
  /** The label of the action that runs it: "Apply". */
  action?: string;
  /** Params whose value changes the params. Set or cleared, they are built again, keeping the values that still fit. */
  reshapes?: readonly string[];
  /** Ways in that a search finds (never listed unasked), each opening the invocation with its values. */
  presets?(ctx: Ctx): readonly CommandPreset[];
  /**
   * A select param's name (commands §5.6, Values as rows): the menu's search lists one row per value ("Place · Beside"),
   * each opening the command with it, beside the command's own row. A param that is not a select lists none.
   */
  listValues?: string;
  /** Changes when its presets do for a reason outside the context (a part loaded): the menu lists them again. */
  presetsChanged?: ReadonlyState<unknown>;
  /** What it starts with, however it is started (commands §2.5), e.g. from the selection. */
  defaults?(ctx: Ctx): CommandArgs;
  /**
   * What it would do, handed to the `PreviewSink` as it is: while its invocation is open and its sentence complete, and,
   * for one that runs at once, while its row is highlighted in the menu (commands §4.5).
   */
  preview?(args: CommandArgs, ctx: Ctx): unknown;
  /**
   * How much it would do, in a few words ("412 items"), shown on its highlighted row: computed for that row only, and
   * `signal` aborts when the highlight moves (commands §4.5). Commands that run at once only.
   */
  count?(args: CommandArgs, ctx: Ctx, signal: AbortSignal): string | undefined | Promise<string | undefined>;
  /**
   * A last check across fields before running; a message blocks the run. `{ message, code, data? }` as for `when`: a
   * host's run is `invalid` with `detail` `{ code, data }` (commands §4.6).
   */
  check?(args: CommandArgs, ctx: Ctx): string | undefined | CommandRefusal;
  /** What a run may change, which decides what runs beside it (commands §2.4; default `commit`). */
  effect?: CommandEffect;
  /**
   * `false`: once it runs it cannot be stopped, so nothing offers to and `cancel` leaves it (commands §4.7). Default: it
   * can, by its signal. It can always be before its turn.
   */
  cancellable?: boolean;
  /**
   * It waits for the open transactions to end before it queues (commands §4.8): a save or a kept scene never holds a
   * value half dragged. Before the lane, so a transaction's last send is never queued behind it.
   */
  awaitsEdits?: boolean;
  /**
   * What a run would change, changing nothing: answers `run(id, args, { dryRun: true })` (commands §4.6). The value is
   * the command's own (a diff, an export's plan). In `run`'s order; `args` are a `CommandArgs`, typed `object` so a
   * definition may name its own args type.
   */
  dryRun?(args: object, ctx: Ctx, signal: AbortSignal, options?: CommandRunOptions): unknown;
  /**
   * Runs it. Once `signal` aborts (an explicit cancel), settle promptly: reject, or finish if the effect landed. The
   * manager passes `options` on every path (§4.6): the caller's `origin` and `gesture`, and an `onProgress` to report to.
   */
  run(
    args: CommandArgs,
    ctx: Ctx,
    signal: AbortSignal,
    options?: CommandRunOptions,
  ): CommandResult | Promise<CommandResult>;
  /** An assistant may fill this command in from words; the instruction says what the values mean. */
  assist?: { instruction: string; answers?: boolean };
  /**
   * Where it is in the UI (a card's section, a tab): the menu offers to go there instead (⌥↵), for what needs a panel.
   * `title` names the place: "Export › Models".
   */
  view?: { title: string; open(ctx: Ctx): void };
}

/** A node of the command tree for browsing (Select › Expression); groups nest by `parent`. */
export interface CommandGroup {
  id: string;
  title: string;
  icon?: IconName;
  /** The group it sits in; top level without one. */
  parent?: string;
  /** Position among its siblings (lower first; registration order otherwise). */
  order?: number;
  /** An argument set once for every command in the group, at any depth (commands §2.3). */
  shared?: SharedArgument;
}

/** A group's shared argument: one of a few named values. */
export interface SharedArgument {
  /** The arg's name (`mode`). */
  name: string;
  /** What it is called in the menu's header ("Mode"). */
  title: string;
  /** Its values, [value, label]. */
  options: readonly (readonly [value: string, label: string])[];
  /** The value until the person picks another. */
  default: string;
}

/** A ready start of a command: "Load sample… from Model DB". */
export interface CommandPreset {
  /** Unique within its command. */
  id: string;
  /** Said after the command's title: "from Model DB". */
  title: string;
  /** Its title stands by itself: its row says it alone ("Side view", not "Set the camera Side view"). */
  alone?: boolean;
  values: CommandArgs;
  /** Other words it is found by (a source's id). */
  keywords?: readonly string[];
  /**
   * Found only with its command's words ("place bel", not "bel"): its title alone says too little (a value's row from
   * `listValues`). Picked, the command runs with it when no required field is left (else its form opens with it).
   */
  joined?: boolean;
  /** Its row's picture and description, over the command's (commands §5.1). */
  thumbnail?: string;
  description?: string;
}

// --- Ports ------------------------------------------------------------------------------------

/**
 * What a format reads typed text as. A refusal is `invalid` (the text is not the format's: `unreadable` words an
 * assistant may read) or, with `notFound`, `not-found`: it reads, but names nothing there is (commands §2.2).
 */
export type FormatCheck =
  | { ok: true; value: string }
  | {
      ok: false;
      message: string;
      hint?: string;
      unreadable?: boolean;
      notFound?: boolean;
      /** A host's code for it (`struct.scene.not-found`): a host's run carries it as the outcome's `detail`. */
      code?: string;
    };

export interface FormatCompletion {
  value: string;
  label: string;
  detail?: string;
  /**
   * Taking it fills the field's text for editing instead of choosing it (an example expression to adapt): nothing runs
   * until the text is taken as it is.
   */
  fill?: boolean;
  /** What it means, at more length than `detail` (a query read back): shown under the choices while it is highlighted. */
  explanation?: string;
}

/**
 * A format's second control (commands §2.2): a few named values beside the field while it applies to the text (a query's
 * language while the text reads as a query). Its value is the invocation's, per field, passed to the format's calls.
 */
export interface FormatControl {
  label: string;
  options: readonly (readonly [value: string, label: string])[];
  /** The value until the person picks another. */
  default: string;
}

/** A named input type ("selection"): checks typed text into a value and completes it (commands §2.2). */
export interface CommandFormat<Ctx> {
  /** What can be typed, in a few words (shown while the field is active). */
  hint?(ctx: Ctx, control?: string): string | undefined;
  /** `control`: its second control's value for the field, when it has one (else its default is the format's to use). */
  check(value: string, ctx: Ctx, control?: string): FormatCheck;
  complete(text: string, ctx: Ctx, control?: string): FormatCompletion[];
  /** Its second control for this text, if one applies (commands §2.2). */
  control?(text: string, ctx: Ctx): FormatControl | undefined;
  /**
   * How a value it gave reads in the sentence (commands §2.2): an item's ref as its name. Absent or `undefined`:
   * the value itself.
   */
  label?(value: string, ctx: Ctx): string | undefined;
}

export interface CommandFormats<Ctx> {
  get(name: string): CommandFormat<Ctx> | undefined;
}

/** Where previews go (the host draws them); cleared when the invocation closes or runs. */
export interface PreviewSink {
  set(preview: unknown): void;
  clear(): void;
}

export interface AssistRequest<Ctx> {
  command: CommandDefinition<Ctx>;
  /** What it takes. */
  takes: Fields;
  /** Values already set (they stay unless the assistant replaces them). */
  values: CommandValues;
  /** What the person typed, in words. */
  text: string;
  /** The field it was typed into. */
  field?: string;
  ctx: Ctx;
}

export type AssistResult =
  | { kind: 'values'; values: CommandValues; note?: string }
  | { kind: 'answer'; text: string }
  | { kind: 'escalate'; reason: string };

/** Reads words into a command's values. It proposes; nothing runs until confirmed. */
export interface CommandAssistant<Ctx> {
  propose(request: AssistRequest<Ctx>, signal: AbortSignal): Promise<AssistResult>;
}

/**
 * Keys by command id (commands §6.3): a chord or a list of chords (several keys for one command) replaces the
 * command's own, `null` takes it away.
 */
export type KeyBindings = Readonly<Record<string, KeyChord | readonly KeyChord[] | null>>;

/** Where the person's remapped keys are kept (a host's preferences); a store that throws keeps nothing. */
export interface KeymapStore {
  load(): KeyBindings | undefined;
  save(bindings: KeyBindings): void;
}

/** Recently used command ids, most recent first (e.g. kept in the browser). */
export interface RecentsStore {
  load(): string[];
  save(ids: readonly string[]): void;
}

/** One thing a command-menu prefix offers (an item, a saved view, a completion, …): an own action (action §1). */
export interface CommandMenuItem extends OwnAction {
  id: string;
  detail?: string;
  /**
   * A guess at what the text is (a number that may be an id): listed, highlighted only once the person goes to it, so
   * Enter alone does not run it.
   */
  isGuess?: true;
  /**
   * Does it; return true to keep the menu open (it opened an invocation, or typed another prefix), or `{ text }` to put
   * that text in the menu and keep it open (a completion that edits the line rather than runs it).
   */
  run(): boolean | void | { readonly text: string };
}

/**
 * A prefix that turns the menu into another list (`@` an item, `#` a saved view, `calc ` a line of a command language); the host
 * gives them. `char` is matched as the text's start, so a word with its space works.
 */
export interface CommandMenuPrefix {
  char: string;
  title: string;
  /** What to type after it. */
  placeholder?: string;
  /** The rows for the text after the prefix (leading spaces trimmed). */
  items(text: string): readonly CommandMenuItem[];
  /** Its rows are read again when it changes (a part that loads: its rows replace "Loading…" without a keystroke). */
  changed?: ReadonlyState<unknown>;
}
