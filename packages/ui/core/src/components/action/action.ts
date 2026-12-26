/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a part a person presses does (action §1): one shape for a button, a menu's row, a status action, a footer. An
// action is the app's own, or names a command, whose title, icon, key, state and reason a source reads. The source is
// an interface: a part without commands takes no command code.

import { isState, type ReadonlyState, State } from '@molstar/core/reactive';
import { isProductionMode } from '@molstar/core/util/debug';
import { chordId, type KeyChord, type KeysLook, keysLook } from '../../keys/keys.js';
import { onCleanup } from '../../dom/index.js';
import type { IconRef } from '../icon/icon.js';

/** A value, or a state of it that the part follows. */
export type Live<T> = T | ReadonlyState<T>;

/** An action of the app's own: what it is called, and what a press does. */
export interface OwnAction {
  /** What it does: its name, and its words where it shows any. */
  readonly label: Live<string>;
  /** A shorter word for where several stand with their words (`ActionBar`); its `label` stays its name and its tip. */
  readonly short?: Live<string | undefined>;
  readonly icon?: Live<IconRef | undefined>;
  /**
   * Its key, written once (`mod+E`, `Alt+↑`, `Esc`) or as a chord; each part shows it for the platform (`keysLook`). It
   * only says it: the app listens for it (`chordMatches`), or gives a command, whose key runs it.
   */
  readonly keys?: Live<string | KeyChord | undefined>;
  /** Why it cannot run now: greyed, reached by the keyboard still, not run; the reason its tip and its description. */
  readonly reason?: Live<string | undefined>;
  /** Whether what it turns is on; undefined (or none): it is no toggle. */
  readonly on?: Live<boolean | undefined>;
  /** It removes or ends something: in the danger color where the part has one. */
  readonly danger?: boolean;
  /** It works on what a press asked (action §5): shown by every part that draws it, and inert unless `again`. */
  readonly busy?: Live<boolean | undefined>;
  /** How far it is, 0 to 1; none: not known. */
  readonly progress?: Live<number | undefined>;
  /** While `busy` a press is taken still (a value turned back on its way). */
  readonly again?: boolean;
  /** Why what the last press asked did not come about, kept until the next. */
  readonly failed?: Live<string | undefined>;
  /**
   * What a press does; `at`: what was pressed, to place what it opens. None: it only holds a menu. One that takes time
   * is made by `Pending.action` (or by the key it edits, commands §4.8), which gives it `busy`.
   */
  run?(at?: HTMLElement): void;
  readonly command?: undefined;
}

/** An action that is a command, by its id: what is not given here is read from the command, as it is now. */
export interface CommandAction {
  readonly command: string;
  /** What it is run with (the row it is for: `{ component: ref }`). */
  readonly values?: Readonly<Record<string, unknown>>;
  /**
   * The values that say what it is about, by name (`['node']`): a run of the command with these the same is its own,
   * whatever the others (an eye's next value is the opposite of its run's). None: all of them; `[]`: any run of the
   * command. An app's source reads it (commands §7).
   */
  readonly about?: readonly string[];
  /** In place of the command's title (a menu's shorter word). */
  readonly label?: Live<string>;
  /** In place of the command's icon. */
  readonly icon?: Live<IconRef | undefined>;
  readonly short?: undefined;
  /** The command's own, never given beside it. */
  readonly keys?: undefined;
  readonly reason?: undefined;
  readonly on?: undefined;
  readonly danger?: undefined;
  readonly busy?: undefined;
  readonly progress?: undefined;
  readonly again?: undefined;
  readonly failed?: undefined;
  readonly run?: undefined;
}

export type Action = OwnAction | CommandAction;

/** An action as it is now, nothing in it a state. */
export interface ActionNow {
  readonly label: string;
  readonly short?: string;
  readonly icon?: IconRef;
  readonly keys?: string | KeyChord;
  readonly reason?: string;
  readonly on?: boolean;
  readonly danger?: boolean;
  readonly busy?: boolean;
  readonly progress?: number;
  readonly again?: boolean;
  readonly failed?: string;
  run?(at?: HTMLElement): void;
}

/** What reads the actions that name a command (action §2): an app's command manager is one. */
export interface ActionSource {
  /** The action as it is now; none when no such command is registered. For an event (a press, a menu opening). */
  resolve(action: CommandAction): ActionNow | undefined;
  /**
   * Tells `fn` the action as it is, at once and after each change of it (its key, its state, its reason, the command
   * registered or gone), until the returned function is called.
   */
  follow(action: CommandAction, fn: (now: ActionNow | undefined) => void): () => void;
}

/** An action read by a part: what to follow, and what it is now. */
export interface ActionReader {
  /** The states to read it again after; none for an action that never changes. */
  readonly sources: readonly ReadonlyState<unknown>[];
  /** As it is now; none: nothing is drawn. */
  now(): ActionNow | undefined;
  /**
   * A press on it (action §3): an own action runs unless it has a reason or works; a command's goes to its source whatever it
   * showed, which runs it as the person or says why it cannot.
   */
  press(at?: HTMLElement): void;
}

const valueOf = <T>(v: Live<T>): T => (isState(v) ? (v.value as T) : (v as T));

/** The fields given, those left out absent. */
function plain(action: OwnAction): ActionNow {
  const icon = valueOf(action.icon);
  const short = valueOf(action.short);
  const keys = valueOf(action.keys);
  const reason = valueOf(action.reason);
  const on = valueOf(action.on);
  const busy = valueOf(action.busy);
  const progress = busy ? valueOf(action.progress) : undefined;
  const failed = valueOf(action.failed);
  return {
    label: valueOf(action.label),
    ...(short ? { short } : {}),
    ...(icon ? { icon } : {}),
    ...(keys ? { keys } : {}),
    ...(reason ? { reason } : {}),
    ...(on === undefined ? {} : { on }),
    ...(action.danger ? { danger: true } : {}),
    ...(busy ? { busy } : {}),
    ...(progress === undefined ? {} : { progress }),
    ...(action.again ? { again: true } : {}),
    ...(failed ? { failed } : {}),
    ...(action.run ? { run: (at?: HTMLElement) => action.run!(at) } : {}),
  };
}

const sameKeys = (a: ActionNow['keys'], b: ActionNow['keys']) =>
  a === b || (typeof a === 'object' && typeof b === 'object' && chordId(a) === chordId(b));

const sameNow = (a: ActionNow | undefined, b: ActionNow | undefined) =>
  a === b ||
  (!!a &&
    !!b &&
    a.label === b.label &&
    a.short === b.short &&
    a.icon === b.icon &&
    a.reason === b.reason &&
    a.on === b.on &&
    a.busy === b.busy &&
    a.progress === b.progress &&
    a.again === b.again &&
    a.failed === b.failed &&
    sameKeys(a.keys, b.keys));

const NoSources: readonly ReadonlyState<unknown>[] = [];

/** Whether the action names a command. */
export const isCommandAction = (action: Action): action is CommandAction => action.command !== undefined;

/**
 * Reads an action for a part, in the part's scope (a command followed ends with it). One that names a command nobody
 * registered, or given without a source, reads as none: the part draws nothing for it, and it is said once (action §2).
 */
export function readAction(action: Action, source: ActionSource | undefined): ActionReader {
  if (!isCommandAction(action)) {
    const { label, short, icon, keys, reason, on, busy, progress, failed } = action;
    const sources = [label, short, icon, keys, reason, on, busy, progress, failed].filter((v) =>
      isState(v),
    ) as ReadonlyState<unknown>[];
    return {
      sources: sources.length ? sources : NoSources,
      now: () => plain(action),
      press: (at) => {
        if (!valueOf(reason) && (action.again || !valueOf(busy))) action.run?.(at);
      },
    };
  }
  const state = new State<ActionNow | undefined>(undefined, sameNow);
  let gone = false;
  const off = source?.follow(action, (now) => state.set(now));
  onCleanup(() => {
    gone = true;
    off?.();
  });
  // a command made when wanted is made in a microtask: missing only after it
  if (!state.value) queueMicrotask(() => !gone && !state.value && warnMissing(action.command, !!source));
  return {
    sources: [state],
    now: () => state.value,
    press: (at) => source?.resolve(action)?.run?.(at),
  };
}

/** An action as it is now, read once: for an event (a menu's rows as it opens), nothing followed. */
export function actionNow(action: Action, source: ActionSource | undefined): ActionNow | undefined {
  return isCommandAction(action) ? source?.resolve(action) : plain(action);
}

/** The ids said already. */
const said = new Set<string>();

function warnMissing(id: string, sourced: boolean): void {
  if (isProductionMode || said.has(id)) return;
  said.add(id);
  console.warn(
    sourced
      ? `No command "${id}" is registered: what names it draws nothing.`
      : `An action names the command "${id}", and its part has no source of commands: it draws nothing.`,
  );
}

/** Whether a press on it does nothing now: it cannot run, or it works and takes no other press (action §5). */
export const isInert = (now: ActionNow | undefined): boolean => !!now && (!!now.reason || (!!now.busy && !now.again));

/** An action's words where only its name shows (an icon's tip, a reader's name): without the "…" of one that asks. */
export const actionName = (now: ActionNow): string => now.label.replace(/…$/, '');

/** An action's key as a part shows and says it; none without one. The one place `aria-keyshortcuts` comes from. */
export const actionKeys = (now: ActionNow | undefined): KeysLook | undefined =>
  now?.keys ? keysLook(now.keys) : undefined;

/**
 * An action's tip: why it cannot run, or why its last press failed, else what the part says of it (default its name), its key after it. `''`: its name
 * is on it, so without a key there is nothing to say.
 */
export function actionTip(now: ActionNow, says?: string): string | undefined {
  if (now.reason || now.failed) return now.reason || now.failed;
  const keys = actionKeys(now);
  return keys ? `${says || actionName(now)} (${keys.shown})` : (says ?? actionName(now)) || undefined;
}
