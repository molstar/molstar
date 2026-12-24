// @vitest-environment jsdom
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A view taken from its column and placed on the stage, then off (shell §2.1, Placements; A view's handle: a docked
// home).

import { afterEach, describe, expect, it } from 'vitest';
import { flush } from '../../dom/index.js';
import { findView, homeOf } from '../layout.js';
import { type Mounted, microtasks, mountShell, probeView } from './fixture.js';

let mounted: Mounted | undefined;
afterEach(() => {
  mounted?.dispose();
  mounted = undefined;
});

/** Files, Outline and Notes in the left column, in their order; Files shown. */
function mount(home?: true): Mounted {
  const m = mountShell(
    [
      probeView('files', { home: 'left', order: 1, placements: home ? { home } : undefined }),
      probeView('outline', { home: 'left', order: 2 }),
      probeView('notes', { home: 'left', order: 3 }),
    ],
    { moves: 'all', sizes: { left: 200 } },
  );
  m.shell.setArea(1000, 600);
  for (const v of ['notes', 'outline', 'files']) m.shell.show(v);
  flush();
  return (mounted = m);
}

const groupOf = (m: Mounted, ref: string) => findView(m.shell.layout.value, ref)?.group;

describe('a view placed from its column, then off', () => {
  it('without a docked home: off hides it beside the content, out of its column', () => {
    const m = mount();
    const column = groupOf(m, 'files')!.id;
    expect(groupOf(m, 'files')!.views).toEqual(['files', 'outline', 'notes']);
    m.shell.place('files', 'beside', 'right', { by: 'person' });
    expect(groupOf(m, 'outline')!.views).toEqual(['outline', 'notes']);
    m.shell.place('files', 'off', undefined, { by: 'person' });
    expect(groupOf(m, 'files')!.id).not.toBe(column);
    expect(m.shell.layout.value.hidden).toContain('files');
  });
});

describe('a docked home (`placements.home`)', () => {
  it('placed beside, its group shows the next view; off returns it to its tab at its order, shown; one undo step each', () => {
    const m = mount(true);
    const column = groupOf(m, 'files')!.id;
    m.shell.place('files', 'beside', 'right', { by: 'person' });
    expect(m.shell.placements.placed('files')).toEqual({ placement: 'beside', side: 'right' });
    expect(groupOf(m, 'outline')!.views).toEqual(['outline', 'notes']);
    expect(groupOf(m, 'outline')!.active).toBe('outline');
    expect(m.shell.place('files', 'off', undefined, { by: 'person' })).toEqual({ ok: true, changed: true });
    expect(groupOf(m, 'files')!.id).toBe(column);
    expect(groupOf(m, 'files')!.views).toEqual(['files', 'outline', 'notes']);
    expect(groupOf(m, 'files')!.active).toBe('files');
    expect(m.shell.layout.value.hidden).not.toContain('files');
    m.shell.undoLayout();
    expect(m.shell.placements.placed('files')).toEqual({ placement: 'beside', side: 'right' });
  });

  it('over the content: its tab’s place kept, its group showing the next view; `place(ref, ’home’)` brings it back', () => {
    const m = mount(true);
    const column = groupOf(m, 'files')!.id;
    m.shell.place('files', 'over', undefined, { by: 'person' });
    flush();
    expect(m.shell.placements.over.value).toBe('files');
    expect(groupOf(m, 'files')!.id).toBe(column);
    expect(m.shell.shows('outline') && groupOf(m, 'outline')!.active).toBe('outline');
    expect(m.shell.place('files', 'home', undefined, { by: 'person' })).toEqual({ ok: true, changed: true });
    expect(m.shell.placements.over.value).toBeUndefined();
    expect(groupOf(m, 'files')!.active).toBe('files');
    expect(m.shell.layout.value.hidden).not.toContain('files');
    // at home: nothing to do
    expect(m.shell.place('files', 'home', undefined, { by: 'person' })).toEqual({ ok: true, changed: false });
  });

  it('in place of the content, then off: back in its tab, the maximize ended', () => {
    const m = mount(true);
    m.shell.place('files', 'replace', undefined, { by: 'person' });
    expect(m.shell.maximized.value).toBe('files');
    m.shell.place('files', 'off', undefined, { by: 'person' });
    expect(m.shell.maximized.value).toBeUndefined();
    expect(groupOf(m, 'files')!.views).toEqual(['files', 'outline', 'notes']);
    expect(groupOf(m, 'files')!.active).toBe('files');
  });

  it('its pane’s ✕ beside the content returns it home, as off does; one undo step', () => {
    const m = mount(true);
    m.shell.place('files', 'beside', 'right', { by: 'person' });
    flush();
    const pane = m.frame('files')!;
    expect(groupOf(m, 'files')!.id).not.toBe(groupOf(m, 'outline')!.id);
    pane.querySelector<HTMLElement>('button[aria-label="Close Files"]')!.click();
    flush();
    expect(groupOf(m, 'files')!.views).toEqual(['files', 'outline', 'notes']);
    expect(groupOf(m, 'files')!.active).toBe('files');
    expect(m.shell.layout.value.hidden).not.toContain('files');
    m.shell.undoLayout();
    expect(m.shell.placements.placed('files')).toEqual({ placement: 'beside', side: 'right' });
  });

  it('a close at home hides it there, as for any view', () => {
    const m = mount(true);
    m.shell.close('files', { by: 'person' });
    expect(m.shell.layout.value.hidden).toContain('files');
    expect(m.shell.placements.inHomeGroup('files')).toBe(true);
  });

  it('locked: an app’s close and an app’s off still return it home (the lock is the person’s)', () => {
    const m = mount(true);
    m.shell.place('files', 'beside', 'right');
    m.shell.locked.set(true);
    m.shell.close('files');
    expect(m.shell.placements.inHomeGroup('files')).toBe(true);
    expect(m.shell.layout.value.hidden).not.toContain('files');
    m.shell.locked.set(false);
    m.shell.place('files', 'beside', 'right');
    m.shell.locked.set(true);
    m.shell.place('files', 'off');
    expect(m.shell.placements.inHomeGroup('files')).toBe(true);
  });

  it('its home follows where the person put it: moved to the right column, placed beside, off: back in the right column', () => {
    const m = mount(true);
    expect(m.shell.move('files', { kind: 'edge', home: 'right' }, { by: 'person' })).toBeUndefined();
    const right = groupOf(m, 'files')!.id;
    expect(homeOf(m.shell.layout.value, right)).toBe('right');
    m.shell.place('files', 'beside', 'left', { by: 'person' });
    expect(m.shell.placements.placementOf('files')).toBe('beside');
    m.shell.place('files', 'off', undefined, { by: 'person' });
    expect(homeOf(m.shell.layout.value, groupOf(m, 'files')!.id)).toBe('right');
    expect(groupOf(m, 'outline')!.views).toEqual(['outline', 'notes']);
    // never moved: its def's home
    m.dispose();
    const n = mount(true);
    n.shell.place('outline', 'beside', 'right', { by: 'person' });
    n.shell.place('outline', 'home', undefined, { by: 'person' });
    expect(groupOf(n, 'outline')!.views).toEqual(['files', 'outline', 'notes']);
  });

  it('undo of a return from over: the layout back, the view hidden in its tab (over is a state, not the layout)', () => {
    const m = mount(true);
    m.shell.place('files', 'over', undefined, { by: 'person' });
    m.shell.place('files', 'off', undefined, { by: 'person' });
    m.shell.undoLayout();
    expect(m.shell.placements.over.value).toBeUndefined();
    expect(m.shell.layout.value.hidden).toContain('files');
    expect(m.shell.placements.inHomeGroup('files')).toBe(true);
  });

  it('a press takes it out (`pressTarget`), and `off` back', () => {
    const m = mount(true);
    expect(m.shell.placements.pressTarget('files')).toMatchObject({ placement: 'beside' });
    m.shell.place('files', 'beside', undefined, { by: 'person' });
    expect(m.shell.placements.placementOf('files')).toBe('beside');
    m.shell.place('files', 'off', undefined, { by: 'person' });
    expect(groupOf(m, 'files')!.views).toEqual(['files', 'outline', 'notes']);
    expect(groupOf(m, 'files')!.active).toBe('files');
  });

  it('`home` for a view without a docked home: back in its home group too; one whose home is the stage is refused', () => {
    const m = mount();
    m.shell.registerViews([probeView('plot', { home: 'stage' }).def]);
    m.shell.place('outline', 'beside', 'right', { by: 'person' });
    expect(m.shell.place('outline', 'home', undefined, { by: 'person' }).ok).toBe(true);
    expect(groupOf(m, 'outline')!.views).toEqual(['files', 'outline', 'notes']);
    m.shell.place('plot', 'beside', 'right');
    expect(m.shell.place('plot', 'home')).toEqual({ ok: false, reason: m.shell.labels.noSuchPlace });
  });

  it('locked: the person’s off hides it where it is (the way home is a move)', () => {
    const m = mount(true);
    m.shell.place('files', 'beside', 'right');
    m.shell.locked.set(true);
    m.shell.place('files', 'off', undefined, { by: 'person' });
    expect(m.shell.layout.value.hidden).toContain('files');
    expect(m.shell.placements.inHomeGroup('files')).toBe(false);
  });

  it('the focus after its return: its tab, when the focus left with the view (its frame’s ✕ over the content)', async () => {
    const m = mount(true);
    m.shell.place('files', 'over', undefined, { by: 'person' });
    flush();
    const over = m.q<HTMLElement>('[data-over-view="files"]')!;
    over.querySelector<HTMLElement>('[data-input="files"]')!.focus();
    const close = over.querySelector<HTMLElement>('button[aria-label="Close Files"]')!;
    close.focus();
    close.click();
    flush();
    await microtasks();
    await new Promise((r) => setTimeout(r, 0));
    expect(m.shell.placements.over.value).toBeUndefined();
    const tab = document.activeElement as HTMLElement;
    expect(tab.getAttribute('role')).toBe('tab');
    expect(tab.getAttribute('data-ref')).toBe('files');
    expect(tab.getAttribute('aria-selected')).toBe('true');
  });

  it('the focus elsewhere stays', async () => {
    const m = mount(true);
    m.shell.place('files', 'beside', 'right');
    flush();
    const input = document.createElement('button');
    m.main().append(input);
    input.focus();
    m.shell.place('files', 'off', undefined, { by: 'person' });
    flush();
    await new Promise((r) => setTimeout(r, 0));
    expect(document.activeElement).toBe(input);
  });
});
