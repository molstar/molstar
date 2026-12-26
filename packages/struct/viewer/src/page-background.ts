/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What is behind the picture (viewer › Hosts, The canvas alone; Themes): the color the page paints behind a canvas alone,
// shown as its background; the colors a viewer is given for its light and dark themes.

import { type CssColor, parseCssColor } from '@molstar/ui/styles/color';
import { resolveColors } from '@molstar/ui/styles/drawing';
import { codedError, type StructPlugin, type StructPluginSpec } from '@molstar/struct-plugin';

const White = 0xffffff;

const Var = /var\(\s*(--[^\s,()]+)\s*(?:,((?:[^()]|\([^()]*\))*))?\)/;

/**
 * A CSS color as `element` has it; undefined: not a color. `var()` and `currentcolor` are put in by hand: in a property
 * they would fall back in silence to the color around the element.
 */
function cssColor(css: string, element: Element | undefined): CssColor | undefined {
  const plain = parseCssColor(css);
  if (plain) return plain;
  let value = css;
  if (/var\(|currentcolor/i.test(css)) {
    if (!element) return undefined;
    const style = getComputedStyle(element);
    for (let m = Var.exec(value); m; m = Var.exec(value)) {
      const own = style.getPropertyValue(m[1]).trim() || m[2]?.trim();
      if (!own || value.length > 1000) return undefined;
      value = value.replace(m[0], () => own);
    }
    value = value.replace(/currentcolor/gi, () => style.color);
  }
  return parseCssColor(value) ?? (element && resolveColors(element, [value])[0]);
}

/** What is around an element as CSS inherits: the slot it is shown in, its parent, the host of its shadow root. */
const outward = (e: Element): Element | undefined =>
  e.assignedSlot ?? e.parentElement ?? (e.getRootNode() as Partial<ShadowRoot>).host ?? undefined;

/**
 * The color behind `element`: the backgrounds of it and of those around it, each over the next, out to an opaque one;
 * where the page has none, what the browser paints it on (the system's `Canvas`: dark in a dark `color-scheme`). An
 * image or a gradient is no color: it is passed over.
 */
export function pageBackground(element: Element): number {
  const over: CssColor[] = [];
  let color: number | undefined;
  for (let at: Element | undefined = element; at && color === undefined; at = outward(at)) {
    const c = cssColor(getComputedStyle(at).backgroundColor, at);
    if (c?.[1] === 1) color = c[0];
    else if (c?.[1]) over.push(c);
  }
  color ??= cssColor('Canvas', element.ownerDocument.documentElement)?.[0] ?? White;
  return over.reduceRight((under, [c, alpha]) => blend(under, c, alpha), color);
}

/** `over` at `alpha` on `under`, as the page paints it. */
const blend = (under: number, over: number, alpha: number) =>
  [16, 8, 0].reduce((sum, at) => {
    const [u, o] = [(under >> at) & 255, (over >> at) & 255];
    return sum | (Math.round(u + (o - u) * alpha) << at);
  }, 0);

/**
 * A canvas's background: a color (a number, or CSS, the page's own `var(--…)` and `currentcolor` too) or `transparent`:
 * the page shows through.
 */
export type CanvasBackground = number | string;

/** What `background` asks for on `element`'s page (none: the page's own color); throws on what is no color. */
export function backgroundOn(
  element: Element,
  background: CanvasBackground | undefined,
): { readonly color: number; readonly transparent: boolean } {
  if (background === undefined) return { color: pageBackground(element), transparent: false };
  if (background === 'transparent') return { color: pageBackground(element), transparent: true };
  return { color: colorOf(background, element, White), transparent: false };
}

/** Whether a viewer in `element` (the page, without one) can show `css` as its background: an opaque color. */
export const isBackground = (
  css: string,
  element: Element | undefined = typeof document === 'undefined' ? undefined : document.documentElement,
) => cssColor(css, element)?.[1] === 1;

/** Whether a color is the page's: our parser cannot read it alone, so the browser does, on the element. */
const isPages = (c: number | string) => typeof c === 'string' && !parseCssColor(c);

/** A background as a number; `until` for the page's before the element is in it. Throws on what is no opaque color. */
function colorOf(background: number | string, element: Element, until: number): number {
  if (isPages(background) && !element.isConnected && (background as string).trim()) return until;
  if (typeof background === 'number' && Number.isInteger(background) && background >= 0 && background <= White)
    return background;
  const c = typeof background === 'string' ? cssColor(background, element) : undefined;
  const why = !c ? 'a color' : c[1] < 1 ? 'opaque' : undefined;
  if (!why) return c![0];
  const given = typeof background === 'string' ? `"${background}"` : String(background);
  throw codedError('struct.viewer.invalid-value', `The background ${given} is not ${why}`, undefined, undefined, {
    field: 'background',
  });
}

/** A viewer's background: a color (a number, or CSS), or one for its light themes and one for its dark ones. */
export type ViewerBackground = number | string | { readonly light: number | string; readonly dark: number | string };

/** A background's colors: one for the light themes, one for the dark. */
export interface ThemeColors {
  readonly light: number;
  readonly dark: number;
}

const bothOf = (background: ViewerBackground) =>
  typeof background === 'object' && background !== null && 'light' in background && 'dark' in background
    ? background
    : { light: background as number | string, dark: background as number | string };

/** The colors shown in the light and in the dark (white and black until the element is in the page); throws on what is no opaque color (a viewer covers its page). */
export function themeBackgrounds(background: ViewerBackground, element: Element): ThemeColors {
  const { light, dark } = bothOf(background);
  return { light: colorOf(light, element, White), dark: colorOf(dark, element, 0) };
}

/** What the system changes of a page's colors: light or dark, more contrast, its own colors. */
const Media = ['(prefers-color-scheme: dark)', '(prefers-contrast: more)', '(forced-colors: active)'];

/** `element` and those around it, out through the shadow roots it is in. */
function lineOf(element: Element): Element[] {
  const line: Element[] = [];
  for (let e: Element | undefined = element; e; e = outward(e)) line.push(e);
  return line;
}

/**
 * Calls `fn` a frame after anything that may change what a color is on `element`: an attribute, any, of it or around it;
 * a move of it; a transition ended there; the system's scheme. Never more than once a frame. Returns its stop.
 */
export function onPageChange(element: Element, fn: () => void): () => void {
  let frame: number | undefined;
  const soon = () => {
    frame ??= requestAnimationFrame(() => {
      frame = undefined;
      fn();
    });
  };
  let line: Element[] = [];
  const observer = new MutationObserver((records) => {
    if (look() || records.some((r) => r.type === 'attributes')) soon();
  });
  // a color on its way is read as it is then: its end is another reading
  const ended = (e: Event) => line.includes(e.target as Element) && soon();
  let roots = new Set<Node>();
  // out of the page nothing around it is seen: its first box says that it is back
  const placed = typeof ResizeObserver === 'undefined' ? undefined : new ResizeObserver(() => look() && soon());
  /** Follows the elements around it as they are now; whether they changed. */
  const look = () => {
    const now = lineOf(element);
    if (now.length === line.length && now.every((e, i) => e === line[i])) return false;
    line = now;
    observer.disconnect();
    // a parent's children say a move; the element's own are what is drawn in it
    now.forEach((e, i) => observer.observe(e, { attributes: true, childList: i > 0 }));
    for (const r of roots) r.removeEventListener('transitionend', ended);
    roots = new Set(now.map((e) => e.getRootNode()));
    for (const r of roots) r.addEventListener('transitionend', ended);
    for (const r of roots) if (r !== element) observer.observe(r, { childList: true });
    if (element.isConnected) placed?.disconnect();
    else placed?.observe(element);
    return true;
  };
  look();
  const queries = typeof matchMedia === 'function' ? Media.map((m) => matchMedia(m)) : [];
  for (const q of queries) q.addEventListener?.('change', soon);
  return () => {
    observer.disconnect();
    placed?.disconnect();
    for (const r of roots) r.removeEventListener('transitionend', ended);
    for (const q of queries) q.removeEventListener?.('change', soon);
    if (frame !== undefined) cancelAnimationFrame(frame);
  };
}

/** A background followed: `read` for a change nothing here shows (a style sheet swapped), `stop` for good. */
export interface FollowedBackground {
  read(): void;
  stop(): void;
}

/**
 * Tells `fn` a background's colors as the page changes them on `element` (viewer › Themes, The page's colors): a color
 * our parser cannot read is the page's. Equal ones are not told, and one that is no color any more leaves the last. On an
 * element not in the page yet it is read at its first box, and `refused` told of one that is none then.
 */
export function followBackground(
  background: ViewerBackground,
  element: Element,
  fn: (c: ThemeColors) => void,
  refused: (error: unknown) => void,
): FollowedBackground {
  const { light, dark } = bothOf(background);
  if (!isPages(light) && !isPages(dark)) return { read() {}, stop() {} };
  let last = themeBackgrounds(background, element);
  const colorNow = (c: number | string) => (typeof c === 'string' ? cssColor(c, element) : ([c, 1] as const));
  let waits = !element.isConnected;
  const read = () => {
    if (!element.isConnected) return;
    if (waits) {
      waits = false;
      try {
        themeBackgrounds(background, element);
      } catch (e) {
        return refused(e);
      }
    }
    const [l, d] = [colorNow(light), colorNow(dark)];
    if (l?.[1] !== 1 || d?.[1] !== 1 || (l[0] === last.light && d[0] === last.dark)) return;
    last = { light: l[0], dark: d[0] };
    fn(last);
  };
  return { read, stop: onPageChange(element, read) };
}

/**
 * Tells `fn` the color painted behind `element` (`pageBackground`), now and as the page changes it (viewer › Hosts ›
 * Panels alone, Look); not in the page yet, at its first box.
 */
export function followBehind(element: Element, fn: (color: number) => void): FollowedBackground {
  let last: number | undefined;
  const read = () => {
    if (!element.isConnected) return;
    const now = pageBackground(element);
    if (now === last) return;
    last = now;
    fn(now);
  };
  read();
  return { read, stop: onPageChange(element, read) };
}

/** `spec` drawn on a page's background: a transparent one with no checkers. */
export function onPage(spec: StructPluginSpec, { transparent }: { readonly transparent: boolean }): StructPluginSpec {
  if (!transparent) return spec;
  const config = (spec.config ?? {}) as Record<string, any>;
  const overrides = config.settings?.overrides ?? {};
  const look = config.canvas?.lookDefaults;
  const own = look && look !== 'engine' ? look : {};
  return {
    ...spec,
    config: {
      ...config,
      settings: {
        ...config.settings,
        overrides: { ...overrides, device: { checkeredTransparentBackground: false, ...overrides.device } },
      },
      canvas: {
        ...config.canvas,
        lookDefaults: { ...own, background: { ...own.background, transparent: true } },
      },
    } as StructPluginSpec['config'],
  };
}

/**
 * Shows `color` over the look's background while that is the one the view started with: a background a session, a
 * MolViewSpec or a run sets is the one shown. A view effect: the look, and what is saved of it, keeps its own.
 */
export function showBackground(plugin: StructPlugin, color: number): { set(color: number): void; stop(): void } {
  const { canvas } = plugin.models;
  const at = canvas.look();
  const start = at.value.background;
  const follow = () => {
    const now = at.value.background;
    const own = canvas.backgroundSet().value || now.color !== start.color || now.style.name !== start.style.name;
    void plugin.commands.run('canvas.set-shown-background', { color: own ? null : color }, { origin: 'host' });
  };
  const subs = [at.subscribe(follow), canvas.backgroundSet().subscribe(follow)];
  return {
    set(next) {
      color = next;
      follow();
    },
    stop() {
      for (const s of subs) s.unsubscribe();
    },
  };
}
