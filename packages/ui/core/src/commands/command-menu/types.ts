/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the command menu takes (commands §5): its props, a command's own form, a field editor by format, the assistant.

import type { ReadonlyState, State } from '@molstar/core/reactive';
import type { CommandParams } from '../fields.js';
import type { CommandInvocation } from '../invocation.js';
import type { CommandManager } from '../manager.js';
import type { FieldChoices } from '../sentence.js';
import type { CommandArgs, CommandDefinition, CommandMenuItem, CommandMenuPrefix } from '../types.js';
import type { Child } from '../../dom/index.js';
import type { CommandMenuFind } from './find.js';
import type { CommandMenuLabels } from './labels.js';

export interface CommandMenuProps {
  manager: CommandManager<any>;
  /** Closes the menu (Esc on the list, a press on the scrim, a command that ran). */
  onClose(): void;
  /** Text to start with ("select "). */
  initial?: string;
  /**
   * What it was opened for (an item: `{ target: id }`), offered to every command picked in it (commands §5.1): taken
   * where the command takes it, in its form or its run, and judged by its `when`.
   */
  values?: CommandArgs;
  /** Prefixes that turn the menu into another list (`@`, `#`, `pymol `); `?` help is built in. */
  prefixes?: readonly CommandMenuPrefix[];
  /**
   * The rows of a text that is itself something to act on (an id, an address: "Load 1CBS from PDB"), after the commands
   * with a word of a name that starts with it, before those of its letters elsewhere (commands §5.1). Asked at every keystroke: it answers at once, by the
   * text alone.
   */
  rowsOf?(text: string): readonly CommandMenuItem[];
  /** Opens inside this group. */
  group?: string;
  /**
   * Where it opens (commands §5.1): `centred` (default) over its container, wherever it was opened from; `anchored`
   * under `anchor` (its button), locked to `group` (no going up past it).
   */
  placement?: 'centred' | 'anchored';
  /** The element an anchored menu opens under. */
  anchor?: Element;
  /**
   * What a centred menu is centred on (a stage), found from the scrim (commands §5.1): its rect, not the viewport's nor
   * the scrim's container's; full width of it below `narrowBelow`.
   */
  within?(scrim: HTMLElement): Element | undefined;
  /** The width of `within` below which the menu takes all of it. */
  narrowBelow?: number;
  /**
   * The scrim lets the pointer through (commands §5.1): what is behind stays usable (a canvas turns), and the host
   * closes the menu on a press outside it (its own rule: a click there does nothing else). Default: the scrim is modal,
   * a press on it closes the menu.
   */
  passThrough?: boolean;
  /**
   * Where the focus goes as the menu closes when what opened it is gone (a run removed it): the host's root, so its keys
   * (the menu's own) still reach it (commands §5.1). None: the focus stays where the page puts it.
   */
  returnFocus?(): HTMLElement | null | undefined;
  /**
   * Where a command lives, for "Open in …" (⌥↵): the host's, over the command's own `view` (a host whose definitions do
   * not carry one: commands §5.3).
   */
  openIn?(command: CommandDefinition<any>): { title: string; open(): void } | undefined;
  /** The assistant: typed words get an Ask row. */
  assistant?: CommandMenuAssistant;
  /** Opens the app's help (a `HelpView`): the first row of `?`, then the menu closes. */
  help?: () => void;
  /** Opened for one command from elsewhere: its sentence is the menu, so Esc (and ⌫ past its start) closes the menu. */
  direct?: boolean;
  /** Commands' own forms, by command id (commands §5.4). */
  forms?: Readonly<Record<string, CommandFormView>>;
  /**
   * Draws the params a sentence does not hold (commands §5.3, the Options fold): `OptionsForm` of `forms/params`, or the
   * host's own. None: no fold, and no form's code is loaded.
   */
  options?: CommandOptionsView;
  /** Field editors by format name (commands §5.4): drawn in place of the choices while a field of that format is active. */
  fieldViews?: Readonly<Record<string, CommandFieldView>>;
  /** Find sources and what their rows do (commands §5.6): a find mode by a source's prefix, or `findMode`. */
  find?: CommandMenuFind<any>;
  /**
   * Opens in find mode (needs `find`): every source (`true`), or one by id; `initial` its query. A state: the app moves
   * the open menu to find and back by it, with an empty box; left by a key, the menu clears it.
   */
  findMode?: FindScope | State<FindScope | undefined>;
  /** The menu's words, over the defaults (commands §5.7). */
  labels?: Partial<CommandMenuLabels>;
}

/** What find mode asks: every source, or one by id. */
export type FindScope = true | string;

/**
 * The options of a sentence as a form takes them: what they are, as the command's `params` gave them, their values as
 * they are now, and the setter.
 */
export interface CommandOptions {
  readonly params: CommandParams;
  readonly values: ReadonlyState<Readonly<Record<string, unknown>>>;
  set(name: string, value: unknown): void;
}
export type CommandOptionsView = (options: CommandOptions) => Child;

/** What a command's own form and a field editor get: the invocation to edit, and the input's keys first. */
export interface CommandViewProps {
  manager: CommandManager<any>;
  invocation: CommandInvocation<any>;
  /** Runs the command as Enter does. */
  run(): void;
  /** A key in the menu's input, before the menu acts on it: true takes it. */
  keys(handler: (e: KeyboardEvent) => boolean): void;
}

/** A command's own form (commands §5.4), under the sentence's choices. */
export interface CommandFormView {
  /** The fields it draws itself: while one is active, the menu lists no choices for it. */
  fields?: readonly string[];
  /** `false`: it draws the params past the sentence itself; the Options fold is not shown. */
  options?: false;
  render(props: CommandViewProps): Child;
}

/** What a field editor gets: the field it edits and its choices, besides the invocation. */
export interface CommandFieldViewProps extends CommandViewProps {
  /** The param name of the field. */
  field: string;
  /** The field's choices as the layer lists them (filtered by what is typed). */
  choices: ReadonlyState<FieldChoices | undefined>;
  /** Sets the field's value (and moves on, as taking a choice does). */
  set(value: string | number | boolean): void;
}

/** An editor for a kind of field many commands share (a color's swatches), by format name (commands §5.4). */
export interface CommandFieldView {
  render(props: CommandFieldViewProps): Child;
}

/**
 * What the menu asks of an assistant: words read into one command (its sentence opens filled; nothing runs until Enter),
 * or the request handed on; without a model, the setup.
 */
export interface CommandMenuAssistant {
  ready(): boolean;
  /** A command these words fit, with them read as its arguments, if one does. */
  propose(text: string): { command: string; tail?: string } | undefined;
  /** Hands the request on (a turn of the assistant's own). */
  ask(text: string): void;
  /** Opens the model setup. */
  setup(): void;
}
