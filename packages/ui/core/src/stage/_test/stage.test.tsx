/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { State } from '@molstar/core/reactive';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { axeViolations } from '../../testing/axe.js';
import { type Child, DomHost, flush, render, ViewScope } from '../../dom/index.js';
import { classes } from '../_generated/stage.module.css.js';
import type { EmptyMark } from '../empty-stage.js';
import { EmptyMark as DemoMark } from '../_stories/empty-mark.js';
import { BandPlaceholder, standInLines, StagePlaceholder } from '../_stories/placeholders.js';
import { Stage, type StageInsets } from '../stage.js';
import type { HoverLabelModel } from '../../components/hover-label/hover-label-model.js';
import { StageModel } from '../stage-model.js';
import { StageToolbar } from '../toolbar.js';

const css = readFileSync(path.resolve(import.meta.dirname, '../_generated/stage.module.css.ts'), 'utf8');
const hoverCss = readFileSync(
  path.resolve(import.meta.dirname, '../../components/hover-label/_generated/hover-label.module.css.ts'),
  'utf8',
);

// The stage (stage §2): its layers and their pointer rules, the ink, the band's inset measured into the model, the
// empty mark, and axe over its states.

const host = DomHost.requestAnimationFrame;
let queue: ((t: number) => void)[] = [];
let now = 0;
const frames = (n = 1) => {
  for (let i = 0; i < n && queue.length; i++) {
    now += 16;
    const run = queue;
    queue = [];
    for (const f of run) f(now);
  }
};

beforeEach(() => {
  vi.stubGlobal('matchMedia', () => ({ matches: false }));
  vi.spyOn(HTMLCanvasElement.prototype, 'getContext').mockReturnValue(null);
  DomHost.requestAnimationFrame = (f) => {
    queue.push(f);
    return 0;
  };
});

let current: { dispose(): void; stage: StageModel } | undefined;
afterEach(() => {
  current?.dispose();
  current?.stage.dispose();
  current = undefined;
  document.body.innerHTML = '';
  frames(200);
  DomHost.requestAnimationFrame = host;
  queue = [];
  vi.useRealTimers();
});

function mount(
  stage: StageModel,
  slots: () => {
    top?: Child;
    lead?: Child;
    status?: Child;
    chips?: Child;
    corner?: Child;
    topRight?: Child;
    toolbarShown?: boolean | State<boolean>;
    emptyMark?: EmptyMark;
    canvasLabel?: string | State<string>;
    canvasScope?: string;
    canvasKeys?: string;
    insets?: StageInsets | State<StageInsets>;
    hoverLabel?: ((model: HoverLabelModel) => Child) | null;
  } = () => ({}),
  scope = new ViewScope(),
) {
  const container = document.createElement('div');
  document.body.append(container);
  const dispose = render(
    () => (
      <Stage
        model={stage}
        canvas={<StagePlaceholder onHover={(i) => stage.setHover(i === undefined ? [] : standInLines(i))} />}
        {...slots()}
      />
    ),
    container,
    scope,
  );
  current = { dispose, stage };
  const root = container.querySelector<HTMLElement>('[data-msui-stage]')!;
  return {
    root,
    canvas: root.querySelector<HTMLElement>('[data-msui-stage-canvas]')!,
    ink: root.querySelector<HTMLElement>(`.${classes.ink}`)!,
    bottom: root.querySelector<HTMLElement>(`.${classes.bottom}`)!,
  };
}

const wheel = (el: Element, ctrlKey: boolean) => {
  const e = new WheelEvent('wheel', { ctrlKey, bubbles: true, cancelable: true });
  el.dispatchEvent(e);
  return e.defaultPrevented;
};

describe('Stage', () => {
  it('paints the canvas color and themes its chrome by the ink', () => {
    const stage = new StageModel({ empty: false });
    const { root, ink } = mount(stage);
    expect(root.style.getPropertyValue('--msui-stage-color')).toBe('#ffffff');
    expect(ink.getAttribute('data-msui-theme')).toBe('light');
    stage.setBackground('#0b0e14');
    flush();
    expect(root.style.getPropertyValue('--msui-stage-color')).toBe('#0b0e14');
    expect(ink.getAttribute('data-msui-theme')).toBe('dark');
    // The app's color as given, whatever its syntax (a named one, an hsl()).
    stage.setBackground('navy');
    flush();
    expect(root.style.getPropertyValue('--msui-stage-color')).toBe('navy');
    expect(ink.getAttribute('data-msui-theme')).toBe('dark');
    stage.setBackground('hsl(0 0% 95%)');
    flush();
    expect(ink.getAttribute('data-msui-theme')).toBe('light');
  });

  it('a dark canvas in a high contrast UI: its chrome is high contrast, followed as the UI’s theme switches', async () => {
    const stage = new StageModel({ empty: false, background: '#000000' });
    const holder = document.body.appendChild(document.createElement('div'));
    holder.setAttribute('data-msui-theme', 'contrast');
    const { root, ink } = mount(stage);
    holder.append(root);
    await Promise.resolve();
    flush();
    expect(ink.getAttribute('data-msui-theme')).toBe('contrast');
    holder.setAttribute('data-msui-theme', 'blue');
    await Promise.resolve();
    flush();
    expect(ink.getAttribute('data-msui-theme')).toBe('dark');
    holder.setAttribute('data-msui-theme', 'contrast');
    await Promise.resolve();
    flush();
    expect(ink.getAttribute('data-msui-theme')).toBe('contrast');
    // a color only the CSS engine reads: its ink too
    const computed = vi
      .spyOn(window, 'getComputedStyle')
      .mockImplementation(() => ({ backgroundColor: 'rgb(12, 12, 14)' }) as CSSStyleDeclaration);
    stage.setBackground('oklch(0.2 0.01 260)');
    flush();
    expect(ink.getAttribute('data-msui-theme')).toBe('contrast');
    computed.mockRestore();
    holder.remove();
  });

  it('keeps a color the model cannot read, and themes by what the CSS engine makes of it', () => {
    const stage = new StageModel({ empty: false });
    const { root, ink } = mount(stage);
    // jsdom has no oklch(): the computed background as a browser gives it.
    const computed = vi
      .spyOn(window, 'getComputedStyle')
      .mockImplementation(
        (el) => ({ backgroundColor: el === root ? 'rgb(12, 12, 14)' : 'rgba(0, 0, 0, 0)' }) as CSSStyleDeclaration,
      );
    stage.setBackground('oklch(0.2 0.01 260)');
    flush();
    expect(root.style.getPropertyValue('--msui-stage-color')).toBe('oklch(0.2 0.01 260)');
    expect(ink.getAttribute('data-msui-theme')).toBe('dark');
    // Transparent: what is behind it (the first opaque background up the tree).
    computed.mockImplementation(
      (el) =>
        ({ backgroundColor: el === document.body ? 'rgb(20, 20, 20)' : 'rgba(0, 0, 0, 0)' }) as CSSStyleDeclaration,
    );
    stage.setBackground('transparent');
    flush();
    expect(root.style.getPropertyValue('--msui-stage-color')).toBe('transparent');
    expect(ink.getAttribute('data-msui-theme')).toBe('dark');
    computed.mockRestore();
  });

  it('composites a color that is not opaque over what is behind it', () => {
    const stage = new StageModel({ empty: false });
    const { root, ink } = mount(stage);
    // A nearly transparent black over a white page is light; over a black one, dark; a half black over white is grey
    // (0x80: light, its luminance 0.216).
    const behind = { color: 'rgb(255, 255, 255)' };
    const computed = vi.spyOn(window, 'getComputedStyle').mockImplementation(
      (el) =>
        ({
          backgroundColor:
            el === root ? 'rgba(0, 0, 0, 0.05)' : el === document.body ? behind.color : 'rgba(0, 0, 0, 0)',
        }) as CSSStyleDeclaration,
    );
    stage.setBackground('rgba(0,0,0,0.05)');
    flush();
    expect(ink.getAttribute('data-msui-theme')).toBe('light');
    behind.color = 'rgb(0, 0, 0)';
    stage.setBackground('rgba(0,0,0,0.06)');
    flush();
    expect(ink.getAttribute('data-msui-theme')).toBe('dark');
    // Nothing opaque behind it: the page's white.
    computed.mockImplementation(
      (el) => ({ backgroundColor: el === root ? 'rgba(0, 0, 0, 0.5)' : 'rgba(0, 0, 0, 0)' }) as CSSStyleDeclaration,
    );
    stage.setBackground('rgba(0,0,0,0.5)');
    flush();
    expect(ink.getAttribute('data-msui-theme')).toBe('light');
    computed.mockRestore();
  });

  it('resolves a color it could not read again when the theme around it switches (and not for its own ink)', async () => {
    const stage = new StageModel({ empty: false, background: 'var(--app-bg)' });
    const css = { bg: 'rgb(250, 250, 250)' };
    let reads = 0;
    const computed = vi.spyOn(window, 'getComputedStyle').mockImplementation((el) => {
      if (el === document.body) reads++;
      return { backgroundColor: el === document.body ? css.bg : 'rgba(0, 0, 0, 0)' } as CSSStyleDeclaration;
    });
    const { ink } = mount(stage);
    expect(ink.getAttribute('data-msui-theme')).toBe('light');
    const before = reads;
    css.bg = 'rgb(10, 10, 12)';
    document.documentElement.setAttribute('data-msui-theme', 'dark');
    await Promise.resolve();
    expect(ink.getAttribute('data-msui-theme')).toBe('dark');
    expect(reads).toBe(before + 1);
    // Its own ink's theme is no switch around it: nothing read again.
    ink.setAttribute('data-msui-theme', 'light');
    await Promise.resolve();
    expect(reads).toBe(before + 1);
    // A color it reads itself: no reads on a switch.
    stage.setBackground('#ffffff');
    flush();
    document.documentElement.setAttribute('data-msui-theme', 'light');
    await Promise.resolve();
    expect(reads).toBe(before + 1);
    document.documentElement.removeAttribute('data-msui-theme');
    computed.mockRestore();
  });

  // its consumers: the viewer's status line (a toast with Undo) and its selection bar (the row's `selection` slot)
  it("a bar in the corner's row puts the status on a line of its own above it: a message never under the bar", () => {
    const rule = css.slice(css.indexOf('.msui-stage-bottom:has('));
    expect(rule).not.toBe(css);
    expect(rule.slice(0, 300)).toMatch(/"status status"\s*"chips corner"/);
  });

  it('layers the canvas, then the chrome; the slots hold the app’s content', () => {
    const stage = new StageModel({ empty: false });
    const { root, canvas, ink } = mount(stage, () => ({
      top: <p>band</p>,
      lead: <p>lead</p>,
      status: <p>status</p>,
      chips: <p>chips</p>,
      corner: <p>corner</p>,
    }));
    expect([...root.children]).toEqual([canvas, ink]);
    expect(ink.querySelector(`.${classes.band}`)?.textContent).toBe('band');
    expect(ink.querySelector(`.${classes.lead}`)?.textContent).toBe('lead');
    expect(ink.querySelector(`.${classes.status}`)?.textContent).toBe('status');
    expect(ink.querySelector(`.${classes.chips}`)?.textContent).toBe('chips');
    expect(ink.querySelector(`.${classes.corner}`)?.textContent).toContain('corner');
  });

  it('names the canvas the app labels: a focusable group in its keys’ scope; unlabelled, not focusable', () => {
    const label = new State('Sample A');
    const { canvas } = mount(new StageModel({ empty: false }), () => ({
      canvasLabel: label,
      canvasScope: 'canvas',
      canvasKeys: 'R F',
    }));
    expect(canvas.tabIndex).toBe(0);
    expect(canvas.getAttribute('role')).toBe('group');
    expect(canvas.getAttribute('aria-roledescription')).toBe('Canvas');
    expect(canvas.getAttribute('data-msui-scope')).toBe('canvas');
    expect(canvas.getAttribute('aria-keyshortcuts')).toBe('R F');
    label.set('Nothing loaded');
    flush();
    expect(canvas.getAttribute('aria-label')).toBe('Nothing loaded');
    current?.dispose();
    const plain = mount(new StageModel({ empty: false })).canvas;
    expect(plain.hasAttribute('tabindex') || plain.hasAttribute('role')).toBe(false);
  });

  it('shows its toolbar as the app says (a value or a state: a pane’s status), hidden faded out', () => {
    const stage = new StageModel({ empty: false });
    const shown = new State(false);
    const { root } = mount(stage, () => ({ corner: <p>tools</p>, toolbarShown: shown }));
    expect(root.getAttribute('data-toolbar')).toBe('hidden');
    expect(root.querySelector(`.${classes.tools}`)?.textContent).toBe('tools');
    shown.set(true);
    flush();
    expect(root.hasAttribute('data-toolbar')).toBe(false);
    current?.dispose();
    stage.dispose();
    const always = mount(new StageModel({ empty: false }), () => ({ corner: <p>tools</p> }));
    expect(always.root.hasAttribute('data-toolbar')).toBe(false);
  });

  it('holds a pinch over the canvas and the bottom bar only; Safari’s gestures on the root', () => {
    const stage = new StageModel({ empty: false });
    const { root, canvas, bottom } = mount(stage, () => ({
      top: <p class="band">band</p>,
      status: <p class="status">s</p>,
    }));
    expect(wheel(canvas.firstElementChild!, true)).toBe(true);
    expect(wheel(canvas, false)).toBe(false);
    expect(wheel(bottom.querySelector('.status')!, true)).toBe(true);
    expect(wheel(root.querySelector('.band')!, true)).toBe(false);
    const g = new Event('gesturestart', { cancelable: true });
    root.dispatchEvent(g);
    expect(g.defaultPrevented).toBe(true);
  });

  it('measures the band into the model and writes the inset for the chrome below it', () => {
    const stage = new StageModel({ empty: false });
    const { root } = mount(stage, () => ({ top: <BandPlaceholder /> }));
    // The band's content as a layout would report it, its fade not counted.
    resize(root.querySelector(`.${classes.band}`)!, 52);
    expect(stage.topInset.value).toBe(52);
    expect(root.style.getPropertyValue('--msui-stage-top-inset')).toBe('52px');
    // Hidden: paused and inert, no inset.
    stage.showBand(false);
    flush();
    const top = root.querySelector<HTMLElement>(`.${classes.top}`)!;
    expect(top.hidden).toBe(true);
    expect(top.hasAttribute('inert')).toBe(true);
    expect(root.style.getPropertyValue('--msui-stage-top-inset')).toBe('0px');
  });

  it('measures its size into the model (compact below 480)', () => {
    const stage = new StageModel({ empty: false });
    const { root } = mount(stage);
    resize(root, 300, 320);
    expect(stage.size.value).toEqual({ width: 320, height: 300 });
    expect(stage.compact.value).toBe(true);
    expect(root.hasAttribute('data-compact')).toBe(true);
  });

  it('is compact below the model’s `compactWidth` (an option)', () => {
    const stage = new StageModel({ empty: false, compactWidth: 800 });
    const { root } = mount(stage);
    resize(root, 600, 700);
    expect(root.hasAttribute('data-compact')).toBe(true);
    resize(root, 600, 900);
    expect(root.hasAttribute('data-compact')).toBe(false);
  });

  it('is compact by the room its insets leave (a docked column over it), not its whole width; none, its box', () => {
    const insets = new State<StageInsets>({ left: 400 });
    const stage = new StageModel({ empty: false });
    const { root } = mount(stage, () => ({ insets }));
    // 800 wide, 400 of it under a docked column: the free rectangle is 400, below 480
    resize(root, 600, 800);
    expect(stage.size.value).toEqual({ width: 400, height: 600 });
    expect(stage.compact.value).toBe(true);
    expect(root.hasAttribute('data-compact')).toBe(true);
    // the column folded: the whole width again, at the change of the insets (no resize)
    insets.set({ left: 28, right: 0 });
    flush();
    expect(stage.size.value.width).toBe(772);
    expect(root.hasAttribute('data-compact')).toBe(false);
    // the top and bottom edges leave the width as it is
    insets.set({ top: 300, bottom: 200 });
    flush();
    expect(stage.size.value).toEqual({ width: 800, height: 600 });
  });

  it('shows the mark after the wait, quiets the canvas, and takes it out when something comes', () => {
    vi.useFakeTimers();
    const stage = new StageModel();
    const { root, canvas } = mount(stage, () => ({ emptyMark: DemoMark }));
    expect(canvas.hasAttribute('data-quiet')).toBe(true);
    expect(root.querySelector('[data-msui-stage-empty]')).toBeNull();
    vi.advanceTimersByTime(700);
    flush();
    const empty = root.querySelector<HTMLElement>('[data-msui-stage-empty]')!;
    expect(empty.getAttribute('data-phase')).toBe('in');
    expect(empty.querySelector('[data-demo-mark]')).not.toBeNull();
    stage.setEmpty(false);
    flush();
    expect(canvas.hasAttribute('data-quiet')).toBe(false);
    expect(empty.getAttribute('data-phase')).toBe('out');
    vi.advanceTimersByTime(250);
    flush();
    expect(root.querySelector('[data-msui-stage-empty]')).toBeNull();
  });

  it('shows no mark by default (the stage is neutral); the wait and the quiet canvas still run', () => {
    vi.useFakeTimers();
    const stage = new StageModel();
    const { root, canvas } = mount(stage);
    vi.advanceTimersByTime(700);
    flush();
    expect(stage.mark.value).toBe('in');
    expect(canvas.hasAttribute('data-quiet')).toBe(true);
    expect(root.querySelector('[data-msui-stage-empty]')).toBeNull();
    expect(root.querySelector('[data-demo-mark]')).toBeNull();
  });

  it('renders the mark again as the stage turns compact; fades it out over the model’s time', () => {
    vi.useFakeTimers();
    const stage = new StageModel({ markFadeOutMs: 400 });
    const seen: boolean[] = [];
    const { root } = mount(stage, () => ({
      emptyMark: (ctx) => {
        seen.push(ctx.compact);
        return <i data-mark="" />;
      },
    }));
    vi.advanceTimersByTime(700);
    flush();
    const empty = root.querySelector<HTMLElement>('[data-msui-stage-empty]')!;
    expect(empty.style.getPropertyValue('--msui-stage-mark-out')).toBe('400ms');
    resize(root, 300, 320);
    resize(root, 300, 360);
    resize(root, 300, 900);
    expect(seen).toEqual([false, true, false]);
    expect(empty.querySelectorAll('[data-mark]')).toHaveLength(1);
  });

  it('feeds the hover label from the canvas, at the corner above the toolbar', async () => {
    const stage = new StageModel({ empty: false });
    const { root } = mount(stage, () => ({ corner: <p>tools</p> }));
    await Promise.resolve();
    const bead = root.querySelector('[data-index="3"]')!;
    bead.dispatchEvent(new PointerEvent('pointerover', { bubbles: true }));
    expect(stage.hover.lines.value).toEqual(standInLines(3));
    bead.dispatchEvent(new PointerEvent('pointermove', { bubbles: true, clientX: 5, clientY: 5 }));
    flush();
    const label = root.querySelector<HTMLElement>(`.${classes.corner} [data-placement]`)!;
    const title = standInLines(3)[0];
    expect(label.textContent).toContain(typeof title === 'string' ? title : title.runs[0].text);
    expect(label.hasAttribute('aria-hidden')).toBe(false);
    stage.setHoverPlacement('cursor');
    flush();
    expect(root.querySelector(`.${classes.corner} [data-placement]`)).toBeNull();
    expect(root.querySelector('[data-placement="cursor"]')).not.toBeNull();
    // the top right: the first of the top-right column (below the band), never in the bottom bar's corner
    stage.setHoverPlacement('top-right');
    flush();
    expect(root.querySelector('[data-placement="cursor"]')).toBeNull();
    const top = root.querySelector<HTMLElement>('[data-placement="top-right"]')!;
    expect(top.parentElement!.classList.contains(classes.topRightParts)).toBe(true);
    expect(root.querySelector(`.${classes.corner} [data-placement]`)).toBeNull();
  });

  it('the app’s own hover label in the stage’s place for it, in the corner at the pointer’s; none with null', () => {
    const stage = new StageModel({ empty: false, hoverPlacement: 'cursor' });
    const { root } = mount(stage, () => ({ hoverLabel: (m) => <b data-own="">{m.lines.value.length}</b> }));
    expect(root.querySelector(`.${classes.corner} [data-own]`)?.textContent).toBe('0');
    expect(root.querySelector('[data-placement]')).toBeNull();
    const none = mount(new StageModel({ empty: false }), () => ({ hoverLabel: null }));
    expect(none.root.querySelector('[data-placement]')).toBeNull();
  });

  it("the top right is one stacked column: the hover label's top-right place first, then the app's (never overlapping)", () => {
    const stage = new StageModel({ empty: false, hoverPlacement: 'top-right' });
    const { root } = mount(stage, () => ({ topRight: <p data-legend="">legend</p> }));
    flush();
    const column = root.querySelector<HTMLElement>('[data-msui-stage-top-right]')!;
    expect([...column.children].map((c) => c.getAttribute('data-placement') ?? 'legend')).toEqual([
      'top-right',
      'legend',
    ]);
    // in a column's flow, not placed on its own: what is under the label moves down while it shows
    expect(css).toMatch(/\.msui-stage-topRightParts \{[^}]*flex-direction: column/);
    expect(hoverCss).toMatch(/\.msui-hover-label-top \{[^}]*position: relative/);
    // hidden, it leaves the flow after its fade (what is under it never sits under the fading label)
    expect(hoverCss).toMatch(/\.msui-hover-label-top\.msui-hover-label-out \{[^}]*display: none/);
    // the label elsewhere: the column holds the app's only
    stage.setHoverPlacement('corner');
    flush();
    expect(column.children.length).toBe(1);
    expect(column.querySelector('[data-legend]')).not.toBeNull();
  });
});

describe('the stage’s styles', () => {
  const empty = readFileSync(path.resolve(import.meta.dirname, '../_generated/empty-stage.module.css.ts'), 'utf8');

  it('shows a hidden toolbar while the focus is in it (a keyboard user never works in an invisible one)', () => {
    // Nested under `.tools` (the generated CSS keeps the nesting).
    const rule = /\.msui-stage-stage\[data-toolbar="hidden"\] &:focus-within \{([^}]*)\}/.exec(css)?.[1];
    expect(rule).toMatch(/opacity: 1/);
    expect(rule).toMatch(/pointer-events: auto/);
  });

  it('a message on the canvas has the toolbar’s surface, a scale bar a halo of the canvas’s color', () => {
    const ink = css.match(/\.msui-stage-ink \{[^}]*\}/)?.[0];
    expect(ink).toContain('--msui-status-surface: var(--msui-surface-raised)');
    expect(ink).toContain('--msui-scale-bar-edge: var(--msui-stage-color, transparent)');
  });

  it('gives a slot’s content the pointer with no specificity (a component’s own rule wins, whatever the order)', () => {
    expect(css).toMatch(/:where\(\.msui-stage-slot\) > \*/);
    expect(css).not.toMatch(/\.msui-stage-slot > \*/);
  });

  it('fades the mark out over the model’s time (`--msui-stage-mark-out`), not a fixed one', () => {
    expect(empty).toMatch(/transition: opacity var\(--msui-stage-mark-out, (250ms|\.25s)\)/);
  });
});

/** Calls the observers of `el` with an entry of its content box, as a layout would. */
function resize(el: Element, height: number, width = 800) {
  const entry = { target: el, contentRect: { width, height } } as unknown as ResizeObserverEntry;
  for (const fn of [...(observers.get(el) ?? [])]) fn([entry], {} as ResizeObserver);
  flush();
}

/** jsdom has no ResizeObserver: a stub keeping the observers by kind. */
const observers = new Map<Element, Set<ResizeObserverCallback>>();
beforeEach(() => {
  observers.clear();
  class Stub {
    readonly #fn: ResizeObserverCallback;
    constructor(fn: ResizeObserverCallback) {
      this.#fn = fn;
    }
    observe(el: Element) {
      let s = observers.get(el);
      if (!s) observers.set(el, (s = new Set()));
      s.add(this.#fn);
    }
    unobserve() {}
    disconnect() {
      for (const s of observers.values()) s.delete(this.#fn);
    }
  }
  vi.stubGlobal('ResizeObserver', Stub);
});

// axe over the stage's states: WCAG 2.2 A and AA and best practices, less what jsdom cannot evaluate (no layout, no
// painted colors) and the page-level rules (the stage is mounted in a bare container).
const Off = [
  'color-contrast-enhanced',
  'scrollable-region-focusable',
  'document-title',
  'html-has-lang',
  'html-lang-valid',
  'landmark-one-main',
  'page-has-heading-one',
  'bypass',
];

const violations = (root: Element) => axeViolations(root, Off);

describe('the stage is accessible (axe)', () => {
  const tools = () => (
    <StageToolbar
      groups={[
        {
          id: 'camera',
          label: 'Camera',
          items: [
            { id: 'reset', icon: 'refresh-cw', label: 'Reset the camera', run: () => {} },
            {
              id: 'mode',
              icon: 'camera',
              label: 'Projection',
              menu: [
                { id: 'p', label: 'Perspective', run: () => {} },
                { id: 'o', label: 'Orthographic', run: () => {} },
              ],
            },
          ],
        },
      ]}
    />
  );
  const states: [string, () => StageModel, (s: StageModel) => ReturnType<NonNullable<Parameters<typeof mount>[1]>>][] =
    [
      ['empty, the mark up', () => new StageModel(), () => ({ emptyMark: DemoMark })],
      [
        'loaded, toolbar and status',
        () => new StageModel({ empty: false }),
        () => ({ corner: tools(), status: <span>Ready</span> }),
      ],
      [
        'a band on top, dark',
        () => new StageModel({ empty: false, background: '#000000' }),
        () => ({ top: <BandPlaceholder selection={[4, 9]} /> }),
      ],
      [
        'hover at the cursor',
        () => new StageModel({ empty: false, hoverPlacement: 'cursor' }),
        () => ({ corner: tools() }),
      ],
    ];
  for (const [name, make, slots] of states) {
    it(name, async () => {
      vi.useFakeTimers();
      const stage = make();
      const { root } = mount(stage, () => slots(stage));
      vi.advanceTimersByTime(700);
      stage.setHover(standInLines(2));
      flush();
      vi.useRealTimers();
      expect(await violations(root)).toBe('');
    });
  }
});
