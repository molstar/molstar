// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The stage pane's contract (viewer › Layout › Stage panes): available while its `when` holds, closed when it turns
// false; the marks it owns cleared when it closes and kept across its tabs (EC-226); a floating pane kept inside the
// stage (EC-359); the sheet when compact. Its chrome is a chunk, loaded ahead here.

import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import { State } from '@molstar/core/reactive';
import { domView } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructViewerSpec, type StagePanePart, type StructViewerSpec } from '../index.js';
import { DefaultStagePaneBox } from '../spec.js';
import { findView, setHidden, viewOpen } from '@molstar/ui/shell/layout';
import { loadPaneChrome } from '../panes.js';
import { defaultPlugin, load1cbs, microtasks, mountViewer } from './fixture.js';

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await defaultPlugin();
  await load1cbs(plugin);
  await loadPaneChrome();
});
afterAll(async () => {
  await plugin?.dispose();
});
let close: (() => Promise<void>) | undefined;
afterEach(async () => {
  await close?.();
  close = undefined;
  await plugin.commands.run('storage.clear', { confirm: true });
  await plugin.settle();
});

const run = (id: string, args: object = {}) =>
  (plugin.commands as unknown as { run(id: string, a: object): Promise<{ ok: boolean; detail?: unknown }> }).run(
    id,
    args,
  );

const pane = (id: string, label: string, extra: Partial<StagePanePart> = {}): StagePanePart => ({
  place: 'stage-pane',
  id,
  label,
  icon: 'layout-grid',
  view: domView(() => {
    const el = document.createElement('div');
    el.setAttribute('data-pane-body', id);
    return el;
  }),
  ...extra,
});

const timers = { setTimeout: () => 0, clearTimeout: () => {} };

async function mount(panes: StagePanePart[], extra: Partial<StructViewerSpec> = {}) {
  const d = DefaultStructViewerSpec();
  const m = await mountViewer(plugin, { ...d, ...extra, places: [...d.places, ...panes] }, { timers });
  close = m.close;
  m.viewer.shell.setArea(1000, 700);
  return m;
}

describe('the stage pane', () => {
  it('closed when its `when` turns false; `view.open` refused while it is false (struct.viewer.view-unavailable)', async () => {
    const on = new State(true);
    const m = await mount([pane('ext.pane.pae', 'PAE', { when: () => on })]);
    await run('view.open', { view: 'pae' });
    await microtasks();
    expect(viewOpen(m.viewer.shell.layout.value, 'ext.pane.pae')).toBe(true);
    on.set(false);
    await microtasks();
    expect(m.viewer.shell.shows('ext.pane.pae')).toBe(false);
    const r = await run('view.open', { view: 'pae' });
    expect(r).toMatchObject({ ok: false, detail: { code: 'struct.viewer.view-unavailable' } });
    on.set(true);
    expect((await run('view.open', { view: 'pae' })).ok).toBe(true);
  });

  it('EC-226: the marks a pane owns are kept across its tabs and cleared when it closes', async () => {
    await mount([pane('ext.pane.pae', 'PAE'), pane('ext.pane.rama', 'Ramachandran')]);
    const marks = () => plugin.models.highlight.marks.value;
    await run('view.open', { view: 'pae' });
    expect((await run('highlight.mark', { owner: 'ext.pane.pae', target: 'A:1-10' })).ok).toBe(true);
    expect(marks().has('ext.pane.pae')).toBe(true);
    // another pane's tab: the first stays open, its marks kept
    await run('view.open', { view: 'rama' });
    await microtasks();
    expect(marks().has('ext.pane.pae')).toBe(true);
    await run('view.close', { pane: 'pae' });
    await plugin.settle();
    expect(marks().has('ext.pane.pae')).toBe(false);
  });

  it('a pane toolbar button is pressed while its pane is shown, not while another panel covers it; a press shows it, shown closes it', async () => {
    const m = await mount([
      pane('ext.pane.pae', 'PAE'),
      {
        place: 'canvas-toolbar',
        id: 'ext.toolbar.pae',
        label: 'PAE plot',
        icon: 'layout-grid',
        group: 'ext',
        pane: 'ext.pane.pae',
      },
    ]);
    const button = () =>
      [...m.el.querySelectorAll<HTMLButtonElement>('button')].find((b) => b.getAttribute('aria-label') === 'PAE plot')!;
    expect(button().getAttribute('aria-pressed')).toBe('false');
    button().click();
    await microtasks();
    expect(m.viewer.panes.value).toEqual(['ext.pane.pae']);
    expect(button().getAttribute('aria-pressed')).toBe('true');
    await run('view.open', { view: 'settings' });
    await microtasks();
    expect(m.viewer.panes.value).toEqual(['ext.pane.pae']);
    expect(button().getAttribute('aria-pressed')).toBe('false');
    button().click();
    await microtasks();
    expect(button().getAttribute('aria-pressed')).toBe('true');
    expect(m.viewer.shell.shows('ext.pane.pae')).toBe(true);
    button().click();
    await microtasks();
    expect(m.viewer.panes.value).toEqual([]);
  });

  it("EC-226: one of two panes closed by the shell (its window's ✕) clears its marks only; the viewer's end clears the rest", async () => {
    const m = await mount([pane('ext.pane.pae', 'PAE'), pane('ext.pane.rama', 'Ramachandran')]);
    const marks = () => plugin.models.highlight.marks.value;
    await run('view.open', { view: 'pae' });
    await run('view.pop-out', { pane: 'pae' });
    await run('view.open', { view: 'rama' });
    await run('highlight.mark', { owner: 'ext.pane.pae', target: 'A:1-10' });
    await run('highlight.mark', { owner: 'ext.pane.rama', target: 'A:20-30' });
    // the window's ✕: the shell closes it, not a command
    m.viewer.shell.close('ext.pane.pae');
    await plugin.settle();
    expect(marks().has('ext.pane.pae')).toBe(false);
    expect(marks().has('ext.pane.rama')).toBe(true);
    await close!();
    close = undefined;
    await plugin.settle();
    expect(marks().has('ext.pane.rama')).toBe(false);
  });

  it('the shell told who: the person’s command as theirs with no undo step, a script’s as the app’s; one change a move', async () => {
    const m = await mount([pane('ext.pane.pae', 'PAE')]);
    const shell = m.viewer.shell;
    const told: string[] = [];
    const lists: (readonly string[])[] = [];
    const off = shell.onChange((c) => told.push(c.by));
    const sub = m.viewer.panes.subscribe((p) => lists.push(p));
    const as = async (id: string, args: object, origin?: 'person' | 'script') => {
      told.length = 0;
      await (plugin.commands as unknown as { run(id: string, a: object, o?: object): Promise<unknown> }).run(
        id,
        args,
        origin && { origin },
      );
      return [...told];
    };
    expect(await as('view.open', { view: 'pae' }, 'person')).toEqual(['person']);
    expect(await as('view.pop-out', { pane: 'pae' }, 'person')).toEqual(['person']);
    expect(await as('view.dock', { pane: 'pae' }, 'script')).toEqual(['app']);
    expect(await as('view.show-tabs', {}, 'person')).toEqual(['person']);
    expect(await as('view.close', { pane: 'pae' }, 'person')).toEqual(['person']);
    expect(shell.canUndoLayout.value).toBe(false);
    // the open list never emptied on the way of a move
    expect(lists).toEqual([[], ['ext.pane.pae'], []]);
    off();
    sub.unsubscribe();
  });

  it('a hold hides an open pane for a while: it stays open, its marks and its kept place too', async () => {
    const m = await mount([pane('ext.pane.pae', 'PAE')]);
    const shell = m.viewer.shell;
    await run('view.open', { view: 'pae' });
    await run('view.pop-out', { pane: 'pae' });
    await run('highlight.mark', { owner: 'ext.pane.pae', target: 'A:1-10' });
    const rect = findView(shell.layout.value, 'ext.pane.pae')!.window!.rect;
    const hold = shell.hold('tour', (l) => setHidden(l, 'ext.pane.pae', true));
    await plugin.settle();
    expect(shell.shows('ext.pane.pae')).toBe(false);
    expect(m.viewer.panes.value).toEqual(['ext.pane.pae']);
    expect(plugin.models.highlight.marks.value.has('ext.pane.pae')).toBe(true);
    hold.release();
    expect(shell.shows('ext.pane.pae')).toBe(true);
    expect(findView(shell.layout.value, 'ext.pane.pae')!.window!.rect).toEqual(rect);
  });

  it('a floating pane opens inside the canvas below the sequence band, in its free corner', async () => {
    const m = await mount([pane('ext.pane.dist', 'Distances')]);
    const shell = m.viewer.shell;
    await plugin.settle();
    await microtasks();
    const band = shell.bands.boxOf('core.top.sequence')?.size;
    expect(band).toBeGreaterThan(0);
    await run('view.open', { view: 'dist' });
    await run('view.pop-out', { pane: 'dist' });
    const r = shell.layout.value.windows.find((w) => w.group.views.includes('ext.pane.dist'))!.rect;
    const { width, height, inset } = DefaultStagePaneBox;
    // the band's bottom edge and the inset above it; a top corner (the legends hold the right: the left one)
    expect(r).toMatchObject({ y: band! + inset, width, height });
    expect([inset, 1000 - width - inset]).toContain(r.x);
  });

  it('a floating pane opens below the band as drawn: its capped size, none when folded', async () => {
    const m = await mount([pane('ext.pane.dist', 'Distances'), pane('ext.pane.pae', 'PAE')]);
    const shell = m.viewer.shell;
    await plugin.settle();
    await microtasks();
    const group = findView(shell.layout.value, 'core.top.sequence')!.group;
    const { inset } = DefaultStagePaneBox;
    // a kept size past the cap draws at the cap (a tall stage: the pane fits below it)
    shell.setArea(1000, 1400);
    shell.resize(group.id, 5000);
    const cap = shell.bands.capOf('core.top.sequence');
    expect(shell.bands.boxOf('core.top.sequence')?.size).toBe(cap);
    await run('view.open', { view: 'dist' });
    await run('view.pop-out', { pane: 'dist' });
    const at = (id: string) => shell.layout.value.windows.find((w) => w.group.views.includes(id))!.rect;
    expect(at('ext.pane.dist').y).toBe(cap + inset);
    // its corner free again for the next
    shell.close('ext.pane.dist');
    // folded: it takes no room
    shell.bands.fold('core.top.sequence', true);
    await run('view.open', { view: 'pae' });
    await run('view.pop-out', { pane: 'pae' });
    expect(at('ext.pane.pae').y).toBe(inset);
  });

  it('EC-359: a floating pane is kept inside the stage when the stage shrinks', async () => {
    const m = await mount([pane('ext.pane.pae', 'PAE')]);
    const shell = m.viewer.shell;
    await run('view.open', { view: 'pae' });
    await run('view.pop-out', { pane: 'pae' });
    const win = () => shell.layout.value.windows.find((w) => w.group.views.includes('ext.pane.pae'))!;
    shell.setWindowRect(win().group.id, { x: 2000, y: 900, width: 420, height: 480 });
    let r = win().rect;
    expect(r.x + r.width).toBeLessThanOrEqual(1000);
    expect(r.y + r.height).toBeLessThanOrEqual(700);
    shell.setArea(600, 500);
    await microtasks();
    r = win().rect;
    expect(r.x).toBeGreaterThanOrEqual(0);
    expect(r.x + r.width).toBeLessThanOrEqual(600);
    expect(r.y + r.height).toBeLessThanOrEqual(500);
  });

  it("a reload: the kept layout written to the `layout` store, a new viewer restores it, the floating pane at the person's box", async () => {
    const m = await mount([pane('ext.pane.pae', 'PAE')]);
    const shell = m.viewer.shell;
    shell.close('core.tab.snapshots');
    await run('view.open', { view: 'pae' });
    await run('view.pop-out', { pane: 'pae' });
    const win = () => m.viewer.shell.layout.value.windows.find((w) => w.group.views.includes('ext.pane.pae'));
    shell.setWindowRect(win()!.group.id, { x: 100, y: 120, width: 420, height: 480 });
    await m.close();
    close = undefined;
    const kept = plugin.models.settings.group('layout').value as { shell?: { places?: Record<string, unknown> } };
    expect(kept.shell?.places?.['ext.pane.pae']).toEqual({
      floating: true,
      rect: { x: 100, y: 120, width: 420, height: 480 },
    });
    const n = await mount([pane('ext.pane.pae', 'PAE')]);
    expect(n.viewer.shell.hiddenViews.value).toContain('core.tab.snapshots');
    await run('view.open', { view: 'pae' });
    const again = n.viewer.shell.layout.value.windows.find((w) => w.group.views.includes('ext.pane.pae'));
    expect(again?.rect).toEqual({ x: 100, y: 120, width: 420, height: 480 });
  });

  it('`stagePane.open` floating: a pane opens in a window, docked again once the person docked it', async () => {
    const m = await mount([pane('ext.pane.pae', 'PAE')], { stagePane: { open: 'floating' } });
    const at = () => findView(m.viewer.shell.layout.value, 'ext.pane.pae');
    await run('view.open', { view: 'pae' });
    expect(at()?.window).toBeDefined();
    await run('view.dock', { pane: 'pae' });
    await run('view.close', { pane: 'pae' });
    await run('view.open', { view: 'pae' });
    expect(at()?.window).toBeUndefined();
    expect(viewOpen(m.viewer.shell.layout.value, 'ext.pane.pae')).toBe(true);
  });

  it('a second floating pane takes another corner, not the first one’s', async () => {
    const m = await mount([pane('ext.pane.pae', 'PAE'), pane('ext.pane.dist', 'Distances')]);
    m.viewer.shell.setArea(1200, 1200);
    for (const view of ['pae', 'dist']) {
      await run('view.open', { view });
      await run('view.pop-out', { pane: view });
    }
    const [a, b] = m.viewer.shell.layout.value.windows.map((w) => w.rect);
    expect([a.x, a.y]).not.toEqual([b.x, b.y]);
  });

  it('compact: the pane in the sheet over the canvas, never a third column', async () => {
    const m = await mount([pane('ext.pane.pae', 'PAE')], { layout: { mode: 'compact' } });
    await run('view.open', { view: 'pae' });
    await microtasks();
    // its frame in the bottom sheet (open), not a card beside the canvas
    const frame = m.el.querySelector('[data-msui-view="ext.pane.pae"]');
    expect(frame?.getAttribute('data-placement')).toBe('sheet');
    expect(frame?.closest('[data-open="true"]')).toBeTruthy();
    expect(frame?.closest('[data-card]')).toBeNull();
  });
});
