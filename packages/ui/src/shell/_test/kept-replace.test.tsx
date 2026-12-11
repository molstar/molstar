/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A replace that keeps the content's chrome (shell §2.1): the view in the content's share over its ground, the stage's
// line, bottom row and bands kept, the content pane not maximized; Escape and `off` give the content back.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { flush } from '../../dom/index.js';
import { key, type Mounted, mountShell, probeView } from './fixture.js';

let m: Mounted | undefined;
beforeEach(() => {
  vi.stubGlobal('matchMedia', () => ({ matches: false, addEventListener() {}, removeEventListener() {} }));
});
afterEach(() => {
  m?.dispose();
  m = undefined;
});

/** A stand-in stage: a focusable canvas group, its line and its status row. */
function StandIn() {
  return (
    <div data-app-main="" style="position: relative;">
      <div role="group" tabIndex={0} aria-label="Scene" data-canvas="" />
      <div data-msui-stage-toolbar="">
        <button type="button">Measure</button>
      </div>
      <div data-status="">Ready</div>
    </div>
  );
}

function mountKept(docking: 'over' | 'beside' = 'over') {
  m = mountShell(
    [
      probeView('files', { home: 'left' }),
      probeView('table', { home: 'stage', placements: { replaceKeeps: 'chrome' } }),
      probeView('chart', { home: 'stage' }),
      probeView('track', { home: 'band', region: { size: 40 } }),
    ],
    { docking, moves: 'all', sizes: { left: 180 } },
    { main: () => <StandIn /> },
  );
  m.shell.setArea(760, 380);
  m.shell.show('track');
  m.shell.setStageChrome({ top: 44, bottom: 36 });
  flush();
  return m;
}

const kept = (m: Mounted) => m.q<HTMLElement>('[data-in-place-view]');
const hiddenUp = (el: Element) => !!el.closest('[hidden]');

describe('a replace that keeps the content’s chrome', () => {
  it('draws the view in the content’s share; the line, the status row and the bands kept; no maximize', () => {
    const m = mountKept();
    const insets = m.shell.contentInsets.value;
    expect(m.shell.place('table', 'replace')).toEqual({ ok: true, changed: true });
    flush();
    expect(m.shell.maximized.value).toBeUndefined();
    expect(m.shell.placements.placementOf('table')).toBe('replace');
    expect(m.shell.placements.inPlace.value).toBe('table');
    const el = kept(m)!;
    expect(el.querySelector('[data-probe="table"]')).not.toBeNull();
    const c = m.shell.contentRect.value;
    expect(el.style.getPropertyValue('--msui-over-y')).toBe(`${c.y + 44}px`);
    expect(el.style.getPropertyValue('--msui-over-h')).toBe(`${c.height - 80}px`);
    // the content's chrome live: its line, its status row, the band, none hidden, the content not dimmed
    expect(hiddenUp(m.q('[data-msui-stage-toolbar]')!)).toBe(false);
    expect(hiddenUp(m.q('[data-status]')!)).toBe(false);
    expect(m.q('[data-msui-bands] [data-probe="track"]')).not.toBeNull();
    expect(m.q('[data-app-main]')!.parentElement!.hasAttribute('data-dimmed')).toBe(false);
    // the content share's insets: the replacing view's, the same rectangle
    expect(m.shell.contentInsets.value).toEqual(insets);
  });

  it('off gives the content back; a view’s other placements end it', () => {
    const m = mountKept();
    m.shell.place('table', 'replace');
    m.shell.place('table', 'off');
    flush();
    expect(kept(m)).toBeNull();
    expect(m.shell.placements.placementOf('table')).toBe('off');
    m.shell.place('table', 'replace');
    m.shell.place('table', 'beside', 'right');
    flush();
    expect(kept(m)).toBeNull();
    expect(m.shell.placements.placementOf('table')).toBe('beside');
    // at most one replace: a maximize ends the one in place
    m.shell.place('table', 'replace');
    m.shell.place('chart', 'replace');
    expect(m.shell.placements.inPlace.value).toBeUndefined();
    expect(m.shell.maximized.value).toBe('chart');
  });

  it('Escape gives the content back; the focus on its group', () => {
    const m = mountKept('beside');
    m.shell.place('table', 'replace');
    flush();
    const input = kept(m)!.querySelector<HTMLInputElement>('[data-input="table"]')!;
    input.focus();
    const e = key(input, 'Escape');
    expect(e.defaultPrevented).toBe(true);
    expect(kept(m)).toBeNull();
    expect(m.shell.placements.inPlace.value).toBeUndefined();
    expect(document.activeElement).toBe(m.q('[data-canvas]'));
  });

  it('a maximize ends it (shell.maximize, toggleMaximize): no longer in place, no longer drawn', () => {
    const m = mountKept();
    m.shell.place('chart', 'beside', 'right');
    m.shell.place('table', 'replace');
    flush();
    m.shell.maximize('chart');
    flush();
    expect(m.shell.placements.inPlace.value).toBeUndefined();
    expect(kept(m)).toBeNull();
    expect(m.shell.placements.placementOf('table')).toBe('off');
    m.shell.maximize(undefined);
    m.shell.place('table', 'replace');
    m.shell.toggleMaximize('content');
    flush();
    expect(m.shell.placements.inPlace.value).toBeUndefined();
    expect(kept(m)).toBeNull();
  });

  it('a view without it is maximized as before', () => {
    const m = mountKept();
    m.shell.place('chart', 'replace');
    expect(m.shell.maximized.value).toBe('chart');
    expect(m.shell.placements.inPlace.value).toBeUndefined();
  });
});
