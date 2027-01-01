/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The canvas alone (viewer › Hosts › The canvas alone): a structure in an element with one call, no viewer. Its own entry
// (`@molstar/struct-viewer/canvas`), which imports no part of the viewer's UI: the plugin's minimal spec, the page's
// ports, the page's canvas.

import {
  type AssetManagerProvider,
  type CanvasHost,
  createStructPlugin,
  MinimalStructPluginSpec,
  type StructPlugin,
  type StructPluginSpec,
  type StructResult,
  type ClickEvent,
} from '@molstar/struct-plugin';
import { Hover } from '@molstar/struct-plugin/features/hover';
import { CanvasOptionsShape } from './canvas-shapes.js';
import { canvasMessage } from './canvas-words.js';
import { domCanvasHost } from './dom-canvas-host.js';
import { type CanvasTooltip, canvasTooltip, checkTooltip, type Tooltip, type TooltipEvent } from './canvas-tooltip.js';
import { runHostLoads, type StructHostLoad } from './host-loads.js';
import {
  backgroundOn,
  type CanvasBackground,
  type FollowedBackground,
  followBackground,
  onPage,
  showBackground,
} from './page-background.js';
import { pageConfig, pageScrolls } from './mount-input.js';
import { nameCanvas, pageKeys } from './page-keys.js';
import { domPorts } from './ports.js';
import { checkShape } from './shape.js';
import { markElement } from '@molstar/seq-viewer/sequence-call';

export { onPageChange } from './page-background.js';
export type { CanvasBackground, CanvasTooltip, StructHostLoad, Tooltip, TooltipEvent };

/** A load the minimal plugin reads: a file by its URL, an entry of an archive. */
export type StructCanvasLoad = Extract<StructHostLoad, { kind: 'url' | 'entry' }>;

export interface StructCanvasOptions {
  /** Loaded in order once the plugin is made, as the page's own code asks (`host`). */
  readonly loads?: readonly StructCanvasLoad[];
  /** What was clicked: its `target` (none: the background) and `loci()`; its `label` with the `Hover` feature. */
  readonly onClick?: (event: ClickEvent) => void;
  /**
   * What is behind the picture: a color, one of the page's own followed (`var(--…)`, `light-dark()`), or `transparent`. Default the color the page paints behind the element, read
   * once as the canvas is made. A session's or a scene file's own background shows instead.
   */
  readonly background?: CanvasBackground;
  /** The picture by keys once it has the focus, a stop of Tab: arrows turn it, `+` and `-` zoom, `0` shows all. Default off. */
  readonly keys?: boolean;
  /** With `keys`: what a screen reader calls the picture. Default 'A molecular structure, in 3D'. */
  readonly name?: string;
  /**
   * Whose the wheel and one finger are over the picture: `page`, the page's, which they scroll until a press in the
   * picture, as `mount` has it; default `picture`.
   */
  readonly scroll?: 'page' | 'picture';
  /**
   * What is under the pointer, said beside it: Mol*'s own (default, where the plugin has the `Hover` feature), none
   * (`false`), or the page's (`(e) => 'text'`). Its look: `[data-molstar-tooltip]` in the page's CSS.
   */
  readonly tooltip?: Tooltip;
  /** Default `MinimalStructPluginSpec()`, what loads and draws a structure, and `Hover`, what is under the pointer. */
  readonly spec?: StructPluginSpec;
  /** Default the page's (`domCanvasHost`): a host's own canvas, a test's. */
  readonly canvasHost?: (element: HTMLElement) => CanvasHost;
  /** What reads files by their addresses; the read policy stays over it. Default the plugin's own, or the files packed with the page. */
  readonly assets?: AssetManagerProvider;
}

/** A canvas in a page's element. */
export interface StructCanvas {
  readonly plugin: StructPlugin;
  /** Undefined where the plugin has no `Hover`. */
  readonly tooltip: CanvasTooltip | undefined;
  /** The options' loads, their results in order; one that failed is said in the console, never a rejection. */
  readonly loaded: Promise<readonly StructResult[]>;
  /**
   * Reads the page's color again (`background`, or what is painted behind the element): for a change nothing follows, a
   * style sheet swapped.
   */
  readBackground(): void;
  /** The canvas, then the plugin: nothing of either is left in the element. Twice is once. */
  dispose(): Promise<void>;
}

/**
 * A canvas that fills `target` (an element, or its id) and draws what is loaded. Resolves with the plugin usable; the
 * canvas follows (`plugin.canvas`), and one that cannot be made is said in its place, with Retry.
 */
export async function createStructCanvas(
  target: HTMLElement | string,
  options: StructCanvasOptions = {},
): Promise<StructCanvas> {
  const element = typeof target === 'string' ? document.getElementById(target) : target;
  if (!element) throw new Error(`No element with the id "${target}"`);
  checkShape('createStructCanvas', CanvasOptionsShape, options);
  checkTooltip(options.tooltip);
  const { background: given } = options;
  const background = backgroundOn(element, given);
  const own = options.spec ?? { features: [...MinimalStructPluginSpec().features, Hover] };
  const isPages = options.scroll === 'page';
  const spec = isPages ? { ...own, config: pageConfig(own.config) } : own;
  const plugin = await createStructPlugin(onPage(spec, background), {
    ...domPorts(),
    ...(options.assets ? { assets: options.assets } : {}),
  });
  let shown: ReturnType<typeof showBackground> | undefined;
  let follows: FollowedBackground | undefined;
  if ('canvas' in plugin.models) {
    domCanvasHost.request(plugin.models.canvas.backends, {});
    shown = showBackground(plugin, background.color);
    if (given !== undefined && !background.transparent)
      follows = followBackground(given, element, ({ light }) => shown!.set(light), console.error);
  }
  // an element not in the page yet has no page behind it: read at its first box (`follows` waits itself)
  let placed: ResizeObserver | undefined;
  if (shown && !follows && !element.isConnected && typeof ResizeObserver !== 'undefined') {
    placed = new ResizeObserver(() => {
      if (!element.isConnected) return;
      placed!.disconnect();
      shown.set(backgroundOn(element, given).color);
    });
    placed.observe(element);
  }
  const { onClick, canvasHost = domCanvasHost } = options;
  const clicks = onClick && plugin.on('click', onClick);
  const tooltip = canvasTooltip(element, plugin, options.tooltip ?? true);
  const keys = options.keys ? pageKeys(element, plugin) : undefined;

  /** A finger's swipe up or down is the browser's own to scroll with until the press. */
  const touches = (isIn: boolean) => {
    const drawn = element.querySelector('canvas');
    if (drawn) drawn.style.touchAction = isIn ? 'none' : 'pan-y';
  };
  const scrolls = isPages ? pageScrolls(element, touches) : undefined;

  let making: Promise<unknown> = Promise.resolve();
  let message: HTMLElement | undefined;
  let disposed: Promise<void> | undefined;
  const make = () => {
    message?.remove();
    message = undefined;
    making = plugin.attachCanvas(canvasHost(element)).then(
      () => {
        if (isPages) touches(false);
        if (keys) nameCanvas(element, options.name);
      },
      () => {
        const c = plugin.canvas.value;
        // one abandoned by `dispose` is no failure
        if (c.status !== 'failed' || !c.error || disposed) return;
        message = failed(canvasMessage(c.error), make);
        element.append(message);
      },
    );
  };
  make();

  const made: StructCanvas = {
    plugin,
    tooltip,
    loaded: runHostLoads(plugin, options.loads ?? []).then((results) => {
      for (const r of results) if (!r.ok && !disposed) console.error(`Struct*: ${r.message}`, r);
      return results;
    }),
    readBackground() {
      if (follows) follows.read();
      else if (!disposed) shown?.set(backgroundOn(element, given).color);
    },
    dispose() {
      disposed ??= (async () => {
        unmark();
        clicks?.();
        tooltip?.end();
        keys?.();
        scrolls?.();
        follows?.stop();
        placed?.disconnect();
        shown?.stop();
        message?.remove();
        await plugin.dispose();
        await making;
      })();
      return disposed;
    },
  };
  const unmark = markElement(
    element,
    () => made,
    (o) => plugin.describe(o),
  );
  return made;
}

/** Why there is no canvas, with Retry: plain elements, the page's font and colours. */
export function failed(text: string, retry: () => void): HTMLElement {
  const el = document.createElement('div');
  el.setAttribute('role', 'alert');
  el.setAttribute('data-canvas-failed', '');
  // over the canvas, which a scene that failed has under it
  el.style.cssText =
    'position: relative; z-index: 1; display: grid; place-content: center; justify-items: center; gap: 8px; height: 100%;';
  const p = document.createElement('div');
  p.textContent = text;
  // visual-language-ignore: the canvas alone has no @molstar/ui: the page's own button
  const button = document.createElement('button');
  button.type = 'button';
  button.textContent = 'Retry';
  button.addEventListener('click', retry);
  el.append(p, button);
  return el;
}
