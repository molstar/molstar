/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// An over view as a card (shell §2.1): its body on a raised card with no header nor ✕, centred in the content's
// rectangle clear of the stage's chrome, at most its `cardMax`; the content dimmed under it by its scrim, not by its
// own opacity; Escape removes it, the focus back on the content's group.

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

function mountCard() {
  m = mountShell(
    [
      probeView('files', { home: 'left' }),
      probeView('crop', { home: 'stage', placements: { overFrame: 'card', cardMax: { width: 400, height: 300 } } }),
      probeView('chart', { home: 'stage' }),
    ],
    { docking: 'over', moves: 'all', sizes: { left: 180 } },
    { main: () => <div role="group" tabIndex={0} aria-label="Scene" data-app-main="" /> },
  );
  m.shell.setArea(760, 380);
  flush();
  return m;
}

const card = (m: Mounted) => m.q<HTMLElement>('[data-over-frame="card"]');
const content = (m: Mounted) => m.q<HTMLElement>('[data-app-main]')!.parentElement!;

describe('an over view as a card', () => {
  it('draws the body on a card, no header nor ✕, in the content’s rectangle clear of the chrome', () => {
    const m = mountCard();
    m.shell.setChrome({ top: 44, bottom: 36 });
    m.shell.place('crop', 'over');
    flush();
    const el = card(m)!;
    expect(el.getAttribute('data-over-view')).toBe('crop');
    expect(el.querySelector('[data-probe="crop"]')).not.toBeNull();
    // its frame's header is not drawn (hidden: its name, menu and close are the line's over item)
    expect(el.querySelector('header')?.hidden).toBe(true);
    expect(el.querySelector('button[aria-label="Close Crop"]')).toBeNull();
    const c = m.shell.contentRect.value;
    expect(el.style.getPropertyValue('--msui-over-x')).toBe(`${c.x}px`);
    expect(el.style.getPropertyValue('--msui-over-y')).toBe(`${c.y + 44}px`);
    expect(el.style.getPropertyValue('--msui-over-h')).toBe(`${c.height - 44 - 36}px`);
    const surface = el.firstElementChild as HTMLElement;
    expect(surface.style.getPropertyValue('--msui-card-w')).toBe('400px');
    expect(surface.style.getPropertyValue('--msui-card-h')).toBe('300px');
    // the scrim dims under it: the content (its line, its status row) keeps its own opacity
    expect(content(m).hasAttribute('data-dimmed')).toBe(false);
    // the chrome moves: the card follows
    m.shell.setChrome({ top: 0, bottom: 0 });
    flush();
    expect(el.style.getPropertyValue('--msui-over-y')).toBe(`${c.y}px`);
  });

  it('a framed view over the content keeps its header, its ✕ and the content’s dim', () => {
    const m = mountCard();
    m.shell.place('chart', 'over');
    flush();
    expect(card(m)).toBeNull();
    expect(m.q('[data-over-view="chart"] button[aria-label="Close Chart"]')).not.toBeNull();
    expect(content(m).hasAttribute('data-dimmed')).toBe(true);
  });

  it('Escape removes it; the focus back on the content’s group', () => {
    const m = mountCard();
    m.shell.place('crop', 'over');
    flush();
    const input = card(m)!.querySelector<HTMLInputElement>('[data-input="crop"]')!;
    input.focus();
    const e = key(input, 'Escape');
    expect(e.defaultPrevented).toBe(true);
    expect(m.shell.placements.over.value).toBeUndefined();
    expect(card(m)).toBeNull();
    expect(document.activeElement).toBe(m.q('[data-app-main]'));
  });
});
