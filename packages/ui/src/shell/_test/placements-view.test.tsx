/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Views placed on the stage drawn (shell §2.1, Placements): the over view in the content's share inset by the stage's
// edge, the content dimmed under it, its ✕ placing it off, its body kept as it moves between its placements.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { flush } from '../../dom/index.js';
import type { ShellOptions } from '../shell-model.js';
import { PaneLinks } from '../pane-map.js';
import { overRung } from '../placements.js';
import { key, microtasks, type Mounted, mountShell, probeView } from './fixture.js';

let m: Mounted | undefined;
beforeEach(() => {
  vi.stubGlobal('matchMedia', () => ({ matches: false, addEventListener() {}, removeEventListener() {} }));
});
afterEach(() => {
  m?.dispose();
  m = undefined;
});

function mountPlacements(options: ShellOptions = {}): Mounted {
  m = mountShell([probeView('files', { home: 'left' }), probeView('chart', { home: 'stage' }), probeView('notes')], {
    docking: 'over',
    moves: 'all',
    sizes: { left: 180 },
    ...options,
  });
  m.shell.setArea(760, 380);
  flush();
  return m;
}

const overView = (m: Mounted) => m.q<HTMLElement>('[data-over-view]');
const content = (m: Mounted) => m.q<HTMLElement>('[data-app-main]')!.parentElement!;

describe('the over view', () => {
  it('lies in the content’s share, inset by the stage’s edge; the content dimmed under it', () => {
    const m = mountPlacements();
    expect(overView(m)).toBeNull();
    m.shell.place('chart', 'over');
    flush();
    const el = overView(m)!;
    expect(el.getAttribute('data-over-view')).toBe('chart');
    expect(el.querySelector('[data-probe="chart"]')).not.toBeNull();
    const c = m.shell.contentRect.value;
    expect(el.style.getPropertyValue('--msui-over-x')).toBe(`${c.x}px`);
    expect(el.style.getPropertyValue('--msui-over-w')).toBe(`${c.width}px`);
    expect(content(m).hasAttribute('data-dimmed')).toBe(true);
    // off: gone, the content as it was
    m.shell.place('chart', 'off');
    flush();
    expect(overView(m)).toBeNull();
    expect(content(m).hasAttribute('data-dimmed')).toBe(false);
  });

  it('its ✕ places it off (the person’s)', () => {
    const m = mountPlacements();
    m.shell.place('chart', 'over');
    flush();
    overView(m)!.querySelector<HTMLButtonElement>('button[aria-label="Close Chart"]')!.click();
    flush();
    expect(m.shell.placements.over.value).toBeUndefined();
    expect(overView(m)).toBeNull();
  });

  it('keeps the view’s body as it moves beside, over and back', () => {
    const m = mountPlacements();
    m.shell.place('chart', 'beside', 'right');
    flush();
    const input = m.q<HTMLInputElement>('[data-input="chart"]')!;
    input.value = 'kept';
    m.shell.place('chart', 'over');
    flush();
    expect(overView(m)!.querySelector('[data-input="chart"]')).toBe(input);
    m.shell.place('chart', 'beside', 'left');
    flush();
    expect(m.q<HTMLInputElement>('[data-input="chart"]')).toBe(input);
    expect(input.value).toBe('kept');
    expect(m.probes.chart.mounts).toBe(1);
  });
});

describe('Escape', () => {
  it('removes the over view and stops there; the focus back on what shows', () => {
    m = mountShell(
      [probeView('chart', { home: 'stage' }), probeView('notes', { home: 'stage' })],
      { moves: 'all' },
      { main: () => <div role="group" tabIndex={0} aria-label="Scene" data-app-main="" /> },
    );
    m.shell.setArea(760, 380);
    m.shell.place('notes', 'replace');
    m.shell.place('chart', 'over');
    flush();
    const input = m.q<HTMLInputElement>('[data-over-view] [data-input="chart"]')!;
    input.focus();
    const e = key(input, 'Escape');
    expect(e.defaultPrevented).toBe(true);
    expect(m.shell.placements.over.value).toBeUndefined();
    expect(m.q('[data-over-view]')).toBeNull();
    // one rung: the maximized pane stays
    expect(m.shell.maximized.value).toBe('notes');
    // the content is away under the replaced view: the focus goes to what shows, the maximized pane (jsdom lays out
    // nothing: shown is no hidden node around it)
    const active = document.activeElement as HTMLElement;
    expect(active.closest('[hidden], [data-shown="false"]')).toBeNull();
    expect(m.frame('notes')!.contains(active)).toBe(true);
    // the next Escape takes the next rung
    key(active, 'Escape');
    expect(m.shell.maximized.value).toBeUndefined();
  });

  it('removes the over view with the focus left on the body, in the shell last used; never for the host page', () => {
    const m = mountPlacements();
    m.shell.place('chart', 'over');
    flush();
    // the focus in the over view's input, then gone (on the body)
    m.q<HTMLInputElement>('[data-over-view] [data-input="chart"]')!.focus();
    (document.activeElement as HTMLElement | null)?.blur();
    expect(document.activeElement).toBe(document.body);
    const e = key(document.body, 'Escape');
    expect(e.defaultPrevented).toBe(true);
    expect(m.shell.placements.over.value).toBeUndefined();
    // nothing over: the body's Escape is left alone
    expect(key(document.body, 'Escape').defaultPrevented).toBe(false);
    // a press on the host page: its Escape is the page's, the focus stays where it was
    m.shell.place('chart', 'over');
    flush();
    (document.activeElement as HTMLElement | null)?.blur();
    const page = document.createElement('div');
    document.body.append(page);
    page.dispatchEvent(new Event('pointerdown', { bubbles: true }));
    expect(key(document.body, 'Escape').defaultPrevented).toBe(false);
    expect(m.shell.placements.over.value).toBe('chart');
    expect(document.activeElement).toBe(document.body);
    page.remove();
  });

  it('is the over placement’s rung: active while a view is over, run once', () => {
    const m = mountPlacements();
    const rung = overRung(m.shell);
    expect(rung.active()).toBe(false);
    m.shell.place('chart', 'over');
    expect(rung.active()).toBe(true);
    rung.run();
    expect(m.shell.placements.over.value).toBeUndefined();
  });
});

describe('the motion', () => {
  /** Every `animate` call (its element and frames), the motion tokens resolved as a theme's are. */
  function animations(reduced: boolean) {
    vi.stubGlobal('matchMedia', (q: string) => ({
      matches: reduced && q.includes('reduce'),
      addEventListener() {},
      removeEventListener() {},
    }));
    const real = getComputedStyle;
    vi.stubGlobal('getComputedStyle', (el: Element) => {
      const s = real(el);
      return {
        getPropertyValue: (p: string) =>
          p === '--msui-motion-base'
            ? reduced
              ? '0ms'
              : '200ms'
            : p === '--msui-ease'
              ? 'ease'
              : s.getPropertyValue(p),
      };
    });
    const calls: { el: Element; frames: Keyframe[] }[] = [];
    const animate = vi.fn(function (this: Element, frames: Keyframe[]) {
      calls.push({ el: this, frames });
      return { cancel() {}, finished: Promise.resolve() } as unknown as Animation;
    });
    Element.prototype.animate = animate as never;
    return calls;
  }
  afterEach(() => {
    delete (Element.prototype as { animate?: unknown }).animate;
  });

  const motion = (el: Element | null | undefined) => el?.getAttribute('data-placement-motion');

  it('only the placed view moves: off to beside a cut, into over a fade, beside to replace a slide', async () => {
    const calls = animations(false);
    const m = mountPlacements();
    m.shell.place('chart', 'beside', 'right');
    await microtasks();
    const pane = () => m.q(`[data-pane="${m.shell.paneNode('chart')}"]`);
    expect(motion(pane())).toBe('cut');
    expect(calls).toHaveLength(0);
    m.shell.place('chart', 'over');
    await microtasks();
    expect(motion(m.q('[data-over-view]'))).toBe('fade');
    expect(calls.map((c) => c.frames[0])).toEqual([{ opacity: 0 }]);
    expect(calls[0].el).toBe(m.q('[data-over-view]'));
    m.shell.place('chart', 'beside', 'right');
    await microtasks();
    expect(motion(pane())).toBe('fade');
    m.shell.place('chart', 'replace');
    await microtasks();
    expect(motion(pane())).toBe('slide');
    expect(calls.at(-1)!.frames[0]).toEqual({ translate: '24px 0px' });
    expect(calls.at(-1)!.el).toBe(pane());
    // the content and the other parts never moved
    expect(calls.every((c) => c.el.matches('[data-pane], [data-over-view]'))).toBe(true);
  });

  it('under reduced motion a slide is a fade at most (its duration 0: nothing plays)', async () => {
    const calls = animations(true);
    const m = mountPlacements();
    m.shell.place('chart', 'beside', 'right');
    m.shell.place('chart', 'replace');
    await microtasks();
    expect(motion(m.q(`[data-pane="${m.shell.paneNode('chart')}"]`))).toBe('fade');
    expect(calls).toHaveLength(0);
  });
});

it('Escape with only the over view: the focus back on the content’s group', () => {
  m = mountShell(
    [probeView('chart', { home: 'stage' })],
    { moves: 'all' },
    {
      main: () => <div role="group" tabIndex={0} aria-label="Scene" data-app-main="" />,
    },
  );
  m.shell.place('chart', 'over');
  flush();
  key(m.q('[data-over-view] [data-input="chart"]')!, 'Escape');
  expect(document.activeElement).toBe(m.q('[data-app-main]'));
});

describe('linked panes', () => {
  it('a link mark on each linked pane, named by the panes it is linked with; gone at Unlink', () => {
    const m = mountPlacements();
    // made after the shell's view: followed
    const links = new PaneLinks(m.shell);
    m.shell.place('chart', 'beside', 'right');
    flush();
    const pane = () => m.q(`[data-pane="${m.shell.paneNode('chart')}"]`)!;
    expect(pane().querySelector('[data-link-mark]')).toBeNull();
    links.link('chart', 'content');
    flush();
    expect(pane().querySelector(':scope > [data-link-mark]')!.getAttribute('aria-label')).toBe('Linked with Main');
    expect(m.q('[data-pane="content"] > [data-link-mark]')!.getAttribute('aria-label')).toBe('Linked with Chart');
    links.unlink('chart');
    flush();
    expect(m.q('[data-link-mark]')).toBeNull();
  });
});
