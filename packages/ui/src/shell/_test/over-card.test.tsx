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
import { derive } from '@molstar/core/reactive';
import { Toolbar } from '../../components/toolbar/toolbar.js';
import { flush, render } from '../../dom/index.js';
import { overItem } from '../placement-items.js';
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
  // the line's stand-in: a toolbar of the over view's items, in the shell's root (its Escape ladder's)
  const line = document.createElement('div');
  m.q('[data-msui-shell]')!.append(line);
  const shell = m.shell;
  const off = render(
    () => (
      <Toolbar
        groups={derive(overItem(shell), (items) => [{ id: 'over', label: 'Over the content', items }])}
        aria-label="Line"
      />
    ),
    line,
  );
  const dispose = m.dispose;
  m = { ...m, dispose: () => (off(), dispose()) };
  flush();
  return m;
}

const card = (m: Mounted) => m.q<HTMLElement>('[data-over-frame="card"]');
const content = (m: Mounted) => m.q<HTMLElement>('[data-app-main]')!.parentElement!;

describe('an over view as a card', () => {
  it('draws the body on a card, no header nor ✕, in the content’s rectangle clear of the chrome', () => {
    const m = mountCard();
    m.shell.setStageChrome({ top: 44, bottom: 36 });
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
    m.shell.setStageChrome({ top: 0, bottom: 0 });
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

describe('the over view’s item', () => {
  const button = (m: Mounted, name: string) =>
    m.q<HTMLButtonElement>(`[aria-label="Line"] button[aria-label="${name}"]`);

  it('none without a view over; its face and a trailing ✕ with one, a card or framed', () => {
    const m = mountCard();
    expect(m.qa('[aria-label="Line"] button')).toEqual([]);
    m.shell.place('crop', 'over');
    flush();
    expect(m.qa('[aria-label="Line"] button').map((b) => b.getAttribute('aria-label'))).toEqual(['Crop', 'Close Crop']);
    m.shell.place('chart', 'over');
    flush();
    expect(button(m, 'Close Chart')).not.toBeNull();
    expect(button(m, 'Crop')).toBeNull();
  });

  it('its menu: the placements, the one it has checked', () => {
    const m = mountCard();
    m.shell.place('crop', 'over');
    flush();
    const items = overItem(m.shell).value;
    const rows = (items[0].menu as { value: readonly { id: string; pressed?: { value: boolean } }[] }).value;
    expect(rows.map((r) => r.id)).toEqual([
      'place:replace',
      'place:beside-right',
      'place:beside-left',
      'place:beside-bottom',
      'place:beside-top',
      'place:over',
      'place:off',
    ]);
    expect(rows.find((r) => r.pressed?.value)?.id).toBe('place:over');
  });

  it('its ✕ places the view off (the person’s); the focus left on the content’s group', () => {
    const m = mountCard();
    m.shell.place('crop', 'over');
    flush();
    const close = button(m, 'Close Crop')!;
    close.focus();
    close.click();
    flush();
    expect(m.shell.placements.over.value).toBeUndefined();
    expect(m.qa('[aria-label="Line"] button')).toEqual([]);
    expect(document.activeElement).toBe(m.q('[data-app-main]'));
  });
});
