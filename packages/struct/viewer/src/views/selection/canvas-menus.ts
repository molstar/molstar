/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The canvas's menus on its element (viewer › Selection › Menus, The ways to one): a viewer's stage and a canvas alone
// attach the same.

import { isClickMove } from '@molstar/core/util/input/click-slop';
import { PluginsOwn, type StructPlugin, type StructResult } from '@molstar/struct-plugin';
import { type OpenRouteOptions, openRouteMenu } from '@molstar/ui/components/context-menu/menu-routes';
import type { ContextMenus } from '@molstar/ui/components/context-menu/routes';
import { pressClosedMenu } from '@molstar/ui/components/popover/dismiss';
import { uiRootOf } from '@molstar/ui/components/popover/float';
import { themeForColor } from '@molstar/ui/stage/canvas-ink';
import { adoptStyles, releaseStyles } from '@molstar/ui/styles/registry';
import { markRoot } from '@molstar/ui/styles/root';
import { ThemeAttribute } from '@molstar/ui/styles/theme';
import { followBehind } from '../../page-background.js';
import { type MenuPoint, menuGestures } from './canvas-menu.js';
import {
  asItGoes,
  canvasTargetAt,
  keyTarget,
  type StageMenuHost,
  type StageMenuTarget,
  stageMenus,
} from './stage-menus.js';

/** The highlight channel of what an open menu is about (plugin › Events, `interaction.channels`). */
const Channel = 'menu';

/**
 * A menu and what it is about: lit while it is open, in the picture and the band (the `menu` channel, over the hover's;
 * the plugin's own doing, no person's), its thing, the selection's pointed at, nothing for a menu about nothing; and
 * the menu closed as that goes.
 */
export function menuAbout(plugin: StructPlugin): Pick<OpenRouteOptions, 'onShow' | 'onClose'> {
  const lights = !!plugin.commands.get('highlight.set');
  const run = (id: string, args: object) => {
    if (!lights) return;
    void (plugin.commands as unknown as Untyped).run(id, { channel: Channel, ...args }, { ...PluginsOwn, quiet: true });
  };
  const clear = () => run('highlight.clear', {});
  let off = () => {};
  return {
    onShow(target, close) {
      const t = target as StageMenuTarget;
      off();
      off = asItGoes(plugin, t, close);
      const thing = t.kind === 'selection' ? t.on : t;
      if (thing?.kind === 'atom') run('highlight.set', { target: thing.target });
      else if (thing?.kind === 'node') run('highlight.set', { part: thing.part });
      else clear();
    },
    onClose() {
      off();
      clear();
    },
  };
}

interface Untyped {
  run(id: string, args: object, options: object): Promise<StructResult>;
}

export interface CanvasMenus {
  /** Whether the canvas's click now is the release of a press held for a menu: taken once. */
  takeClick(): boolean;
  dispose(): void;
}

export interface CanvasMenusOptions {
  readonly menus?: ContextMenus<StageMenuTarget>;
  /** What takes the focus for the canvas (default its element). */
  focus?(): Element | undefined;
  /** The UI root they open in (default the one `el` is in). */
  readonly root?: HTMLElement;
}

/**
 * The canvas's menus on `el`: a right click, a press held on touch, the menu key. What is under the pointer is known only
 * after `scene.pick` answers, so the last press wins: a press, Escape, the wheel or a drag drops one that waits.
 */
export function attachCanvasMenus(el: HTMLElement, host: StageMenuHost, options: CanvasMenusOptions = {}): CanvasMenus {
  const { plugin } = host;
  const { menus = stageMenus(host), focus, root } = options;
  const slop = plugin.config.interaction.clickSlopPx;
  // its first row takes the focus on every path
  const opened: OpenRouteOptions = { keyboard: true, from: el, ...(root ? { root } : {}), ...menuAbout(plugin) };
  /** The press that asks now: an answer to another opens nothing. */
  let asked = 0;
  /** Where the press held for a menu is, until its click is taken or it cannot end in one. */
  let held: MenuPoint | undefined;
  const gestures = menuGestures(el, {
    slopPx: slop.pointer,
    open(at, byHold) {
      held = byHold ? at : undefined;
      const press = ++asked;
      const rect = el.getBoundingClientRect();
      void canvasTargetAt(host, [at.x - rect.left, at.y - rect.top]).then((t) => {
        if (press === asked) openRouteMenu(menus, t, at, opened);
      });
    },
    key() {
      asked++;
      const rect = el.getBoundingClientRect();
      const middle = { x: rect.left + rect.width / 2, y: rect.top + rect.height / 2 };
      openRouteMenu(menus, keyTarget(host, 'canvas'), middle, { ...opened, own: true });
    },
    ...(focus ? { focus } : {}),
  });
  const off = new AbortController();
  const on = <E extends Event>(type: string, f: (e: E) => void) =>
    el.ownerDocument.addEventListener(type, f as (e: Event) => void, {
      capture: true,
      passive: true,
      signal: off.signal,
    });
  const drop = () => {
    asked++;
    held = undefined;
  };
  on('pointerdown', drop);
  on('pointercancel', drop);
  on('wheel', () => void asked++);
  on<KeyboardEvent>('keydown', (e) => {
    if (e.key === 'Escape') asked++;
  });
  on<PointerEvent>('pointermove', (e) => {
    // the finger held moves on: a drag, whose release is no click
    if (held && !isClickMove('touch', Math.hypot(e.clientX - held.x, e.clientY - held.y), slop)) drop();
  });
  return {
    takeClick() {
      const was = held !== undefined;
      held = undefined;
      return was;
    },
    dispose() {
      asked++;
      gestures();
      off.abort();
    },
  };
}

/**
 * The UI root of what opens over `el`: the one it is in, else one made for a page's element, with the styles where it is,
 * light or dark by the color behind it.
 */
export function menuRoot(el: HTMLElement): { readonly root: HTMLElement; end(): void } {
  const around = uiRootOf(el);
  if (around) return { root: around, end() {} };
  const tree = el.getRootNode();
  const shadow = 'host' in tree;
  const styles = (shadow ? tree : el.ownerDocument) as ShadowRoot | Document;
  adoptStyles(styles);
  const root = el.ownerDocument.createElement('div');
  root.style.display = 'contents';
  const behind = followBehind(el, (color) => {
    root.setAttribute(ThemeAttribute, themeForColor(color));
    markRoot(root);
  });
  markRoot(root);
  (shadow ? (tree as ShadowRoot) : el.ownerDocument.body).append(root);
  return {
    root,
    end() {
      behind.stop();
      root.remove();
      releaseStyles(styles);
    },
  };
}

/** `mountCanvasMenus`'s code (its chunk): the menus over a plugin alone, its own press on the canvas's clicks. */
export function attachPluginMenus(plugin: StructPlugin, el: HTMLElement, host: StageMenuHost): () => void {
  const page = menuRoot(el);
  const menus = attachCanvasMenus(el, host, { root: page.root });
  let undo: (() => unknown) | undefined;
  let gone = false;
  void plugin.extensions
    .mount({
      id: 'canvas-menus',
      title: 'Canvas menus',
      init: (ctx) => ctx.canvasClicks.take(() => menus.takeClick() || pressClosedMenu()),
    })
    .then(
      (off) => {
        if (gone) void off();
        else undo = off;
      },
      // the plugin is gone, or its canvas has menus
      () => menus.dispose(),
    );
  return () => {
    gone = true;
    menus.dispose();
    page.end();
    undo?.();
  };
}
