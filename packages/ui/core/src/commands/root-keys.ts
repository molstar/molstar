/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The keys of an app's root (commands §6.7): what a keydown in it, or on the page's body while the app is the one in
// use, runs: the Escape ladder, then the keymap; with the command menu open, only what is the menu's. One function, so
// an app writes no key routing of its own.

import type { ReadonlyState } from '@molstar/core/reactive';
import { delegateEvents } from '../dom/index.js';
import { chordMatches, fieldKeepsChord, isMac, type KeyChord } from '../keys/keys.js';
import { type EscapeLadder, escapeLadder, type EscapeListen, type EscapeRung, plainListen } from './escape.js';

/** What the root's keys ask of the commands: a `CommandManager` has it. */
export interface RootKeyCommands<Command = any> {
  get(id: string): Command | undefined;
  shortcuts(command: Command): readonly KeyChord[];
  handleKey(e: KeyboardEvent, mac?: boolean, how?: { readonly tell?: boolean }): boolean;
}

/** The app's command menu, for the keys that are its own (commands §6.7). */
export interface RootKeyMenu {
  /** Something while the menu is open. */
  readonly open: ReadonlyState<unknown>;
  close(): void;
  /** The command that opens it: its keys close the open menu too. */
  readonly command: string;
  /** Its rung's name for the status (default "Command menu"). */
  readonly title?: string;
}

export interface RootKeysOptions {
  readonly commands: RootKeyCommands;
  /** The app's Escape order (shell §4); the open menu's rung comes after these. */
  readonly rungs?: readonly EscapeRung[] | (() => readonly EscapeRung[]);
  readonly menu?: RootKeyMenu;
  /**
   * A selector of the content that reads its own keys (a stage's canvas): with the focus on nothing they are the
   * content's while the pointer is over it or after a press on it; a press there leaves the menu open.
   */
  readonly content?: string;
  /** The keys the host keeps, Escape too: neither run here nor prevented. */
  keep?(e: KeyboardEvent): boolean;
  /** How it listens (`on` in a view: a paused scope hears nothing); default `addEventListener`. */
  readonly listen?: EscapeListen;
}

/** The mark of the command menu's dialog (commands §5.1). */
const Menu = '[data-msui-command-menu]';

/** A key pressed in the root was meant for the app: refused, it is said (commands §6.1). */
const InRoot = { tell: true };

/** Whether the event came through something inside `root` that matches. */
function within(e: Event, root: HTMLElement, selector: string | undefined): boolean {
  if (!selector) return false;
  for (const n of e.composedPath()) {
    if (n === root) return false;
    if (n instanceof Element && n.matches(selector)) return true;
  }
  return false;
}

/**
 * Routes the keys of `root` (commands §6.7) until disposed; returns its Escape ladder. A key it took is prevented; one
 * nothing took goes on.
 */
export function rootKeys(root: HTMLElement, options: RootKeysOptions): EscapeLadder {
  const { commands, menu, content } = options;
  const doc = root.ownerDocument;
  const base = options.listen ?? plainListen;
  const offs: (() => void)[] = [];
  const kept = (e: KeyboardEvent) => !!options.keep?.(e);
  const onKeys = (target: EventTarget, fn: (e: KeyboardEvent) => void) =>
    base(target, 'keydown', (e) => {
      if (!kept(e as KeyboardEvent)) fn(e as KeyboardEvent);
    });
  const menuOpen = () => !!menu?.open.value;
  const isMenuKey = (e: KeyboardEvent) => {
    const c = menu && commands.get(menu.command);
    return !!c && commands.shortcuts(c).some((chord) => chordMatches(chord, e, isMac()));
  };

  // What has the focus first: the handlers of what is rendered in the root (the open menu's Escape) are run by its own
  // delegating listener (dom §4), so that one is put before these.
  delegateEvents(root);

  // Escape's order
  const own = options.rungs ?? [];
  const menuRung: EscapeRung[] = menu
    ? [{ id: 'command-menu', title: menu.title ?? 'Command menu', active: menuOpen, run: () => menu.close() }]
    : [];
  const rungs = () => [...(typeof own === 'function' ? own() : own), ...menuRung];
  // An Escape ending an IME composition, which the ladder leaves, runs the same rungs. Registered before the ladder.
  offs.push(
    onKeys(root, (e) => {
      if (e.key !== 'Escape' || e.defaultPrevented || !e.isComposing) return;
      const rung = rungs().find((r) => r.active());
      if (!rung) return;
      e.preventDefault();
      rung.run();
    }),
  );
  const ladder = escapeLadder(root, rungs, { listen: (target, _type, fn) => onKeys(target, fn) });
  offs.push(() => ladder.dispose());

  // The focus in the root. An Escape the ladder took is prevented before this hears it.
  offs.push(
    onKeys(root, (e) => {
      if (e.defaultPrevented) return;
      if (menuOpen()) {
        if (!isMenuKey(e)) return;
        e.preventDefault();
        menu!.close();
      } else if (!fieldKeepsChord(e) && commands.handleKey(e, undefined, InRoot)) e.preventDefault();
    }),
  );

  // The focus on nothing (what had it went, or a press where nothing takes it): a key on the page's body is of what had
  // the last press or focus; nothing's at the start, so of two roots one at most answers. An open menu of this root takes
  // its own until that is elsewhere on the page (another app, the host).
  let last: 'root' | 'content' | 'elsewhere' | undefined;
  // the menu closed and what opened it is gone: its key alone, also with the pointer over the content
  let orphaned = false;
  const used = (e: Event) => {
    last = !e.composedPath().includes(root) ? 'elsewhere' : within(e, root, content) ? 'content' : 'root';
  };
  offs.push(
    base(doc, 'pointerdown', used, { capture: true }),
    base(doc, 'focusin', (e) => {
      used(e);
      orphaned = false;
    }),
  );
  const nothing = (t: EventTarget | null) => !t || t === doc || t === doc.body || t === doc.documentElement;
  const overContent = () => !!content && [...root.querySelectorAll(content)].some((el) => el.matches(':hover'));
  const onBodyKey = (e: KeyboardEvent): boolean => {
    if (!menuOpen()) {
      if (last === 'root' && !overContent()) return ladder.handle(e) || commands.handleKey(e);
      return orphaned && isMenuKey(e) && commands.handleKey(e);
    }
    if (last === 'elsewhere') return false;
    if (e.key === 'Escape') {
      // one press, one rung; one the ladder leaves (a composition's) closes the menu
      if (!ladder.handle(e)) menu!.close();
      return true;
    }
    if (e.key !== 'Tab' && !isMenuKey(e)) return false;
    // back into the menu, which is not modal
    const input = root.querySelector<HTMLElement>(`${Menu} [role="combobox"]`);
    input?.focus();
    return !!input;
  };
  offs.push(
    onKeys(doc, (e) => {
      if (e.defaultPrevented || !nothing(e.target) || !onBodyKey(e)) return;
      e.preventDefault();
      // the content's own listener on the window (its keys, a tool's Escape) never sees a key taken here
      e.stopPropagation();
    }),
  );

  if (menu) {
    let wasOpen = false;
    const sub = menu.open.subscribe((open) => {
      const closed = wasOpen && !open;
      wasOpen = !!open;
      // the menu gives the focus back as it goes: read after
      if (closed) queueMicrotask(() => void (orphaned = nothing(doc.activeElement)));
    });
    offs.push(() => sub.unsubscribe());
    // A press outside the open menu closes it and does nothing else: the press and its click are held.
    let held = false;
    offs.push(
      base(
        root,
        'pointerdown',
        (e) => {
          held = menuOpen() && !within(e, root, Menu) && !within(e, root, content);
          if (!held) return;
          e.preventDefault();
          e.stopPropagation();
          menu.close();
        },
        { capture: true },
      ),
      base(
        root,
        'click',
        (e) => {
          if (!held) return;
          held = false;
          e.preventDefault();
          e.stopPropagation();
        },
        { capture: true },
      ),
    );
  }
  return {
    ...ladder,
    dispose() {
      for (const off of offs.splice(0)) off();
    },
  };
}
