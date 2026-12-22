// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { isMac } from '@molstar/ui/commands/keys';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import { DomCounts, domView, flush } from '@molstar/ui/dom';
import { dockPlaces } from '@molstar/ui/shell/dock-read';
import { findView, viewOpen } from '@molstar/ui/shell/layout';
import { viewMenu } from '@molstar/ui/shell/view-menu';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructViewerSpec } from '../index.js';
import { loadExportPanel } from '../views/export/export-view.js';
import { defaultPlugin, holdStyles, key, load1cbs, microtasks, mountViewer } from './fixture.js';

// The shell (viewer › Layout): a test per F-SHELL row, over a real plugin, every move a command.

holdStyles();

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await defaultPlugin();
});
afterAll(async () => {
  await plugin?.dispose();
});
let close: (() => Promise<void>) | undefined;
afterEach(async () => {
  await close?.();
  close = undefined;
  await plugin.commands.run('session.clear', { confirm: true });
  await plugin.commands.run('storage.clear', { confirm: true });
  await plugin.settle();
});

const run = (id: string, args: object = {}) =>
  (plugin.commands as unknown as { run(id: string, a: object): Promise<{ ok: boolean }> }).run(id, args);
const railLabels = (root: Element) =>
  [...root.querySelectorAll('nav button[aria-label]')].map((b) => b.getAttribute('aria-label'));

describe('the shell', () => {
  it('the panels an extension contributes (card parts) are the person’s to move; the viewer’s own stay put', async () => {
    const d = DefaultStructViewerSpec();
    const m = await mountViewer(plugin, {
      ...d,
      places: [
        ...d.places,
        { place: 'card', id: 'ext.card.plot', label: 'Plot', icon: 'layout-grid', view: domView(() => null) },
      ],
    });
    close = m.close;
    const shell = m.viewer.shell;
    expect(shell.mayMove('ext.card.plot')).toBe(true);
    expect(shell.mayMove('core.tab.scene')).toBe(false);
    shell.show('ext.card.plot');
    shell.show('core.tab.scene');
    flush();
    const rows = (ref: string) => viewMenu(shell, ref).map((i) => i.id);
    expect(rows('ext.card.plot')).toEqual(expect.arrayContaining(['float', 'move-to']));
    expect(rows('core.tab.scene')).not.toContain('float');
    // the person's move of a built-in panel is refused; the viewer's own calls still move it
    expect(shell.move('core.tab.scene', { kind: 'edge', home: 'left' }, { by: 'person' })).toMatchObject({
      refused: 'cannotMove',
    });
    expect(shell.move('ext.card.plot', { kind: 'edge', home: 'left' }, { by: 'person' })).toBeUndefined();
    expect(findView(shell.layout.value, 'ext.card.plot')!.group.id).not.toBe('right');
  });

  it('a panel dragged onto the content’s centre still floats a window (no In place nor Over: the stage drop is opt-in)', async () => {
    const d = DefaultStructViewerSpec();
    const m = await mountViewer(plugin, {
      ...d,
      places: [
        ...d.places,
        { place: 'card', id: 'ext.card.plot', label: 'Plot', icon: 'layout-grid', view: domView(() => null) },
      ],
    });
    close = m.close;
    const shell = m.viewer.shell;
    shell.show('ext.card.plot');
    flush();
    // jsdom lays nothing out: every box the whole window, so the content has a centre
    const whole = { x: 0, y: 0, left: 0, top: 0, width: 1000, height: 600, right: 1000, bottom: 600 };
    const spy = vi
      .spyOn(Element.prototype, 'getBoundingClientRect')
      .mockImplementation(() => ({ ...whole, toJSON() {} }) as DOMRect);
    const root = m.el.querySelector<HTMLElement>('[data-msui-shell]')!;
    const { zones } = dockPlaces(shell, root, { kind: 'view', ref: 'ext.card.plot' });
    spy.mockRestore();
    const centre = zones.filter((z) => z.owner === 'content' && z.target.kind !== 'region' && z.target.kind !== 'band');
    expect(centre.map((z) => z.target.kind)).toEqual(['float']);
    expect(centre[0].guide).toBeDefined();
    expect(centre[0].pictogram).toBe('window');
  });

  it('the viewer’s own views cannot be removed by the person (no ✕, no Remove row); an extension’s card can', async () => {
    const d = DefaultStructViewerSpec();
    const m = await mountViewer(plugin, {
      ...d,
      places: [
        ...d.places,
        { place: 'card', id: 'ext.card.plot', label: 'Plot', icon: 'layout-grid', view: domView(() => null) },
      ],
    });
    close = m.close;
    const shell = m.viewer.shell;
    for (const id of ['core.tab.home', 'core.tab.scene']) {
      expect(shell.view(id)?.removable, id).toBe(false);
      expect(shell.close(id, { by: 'person' })).toEqual({ refused: 'cannotRemove', ref: id });
    }
    expect(shell.view('ext.card.plot')?.removable).toBeUndefined();
    shell.show('core.tab.home');
    flush();
    const buttons = (ref: string) =>
      [...m.el.querySelectorAll(`[data-msui-view="${ref}"] header button`)].map((b) => b.getAttribute('aria-label'));
    expect(buttons('core.tab.home')).not.toContain('Close Home');
    shell.show('ext.card.plot');
    flush();
    expect(buttons('ext.card.plot')).toContain('Close Plot');
    expect(viewMenu(shell, 'core.tab.home').map((i) => i.id)).not.toContain('hide');
    expect(shell.close('ext.card.plot', { by: 'person' })).toBeUndefined();
  });

  it("F-SHELL-1, F-SHELL-4, Home's session line, the first render: one mount from empty to loaded", async () => {
    // performance: the default spec's first render in one frame, and nothing more on the next
    const before = DomCounts.render;
    const m = await mountViewer(plugin);
    close = m.close;
    const first = DomCounts.render - before;
    flush();
    expect(DomCounts.render - before).toBe(first);
    expect(m.el.querySelector('nav')).toBeTruthy();
    expect(m.el.querySelector('[data-msui-stage]')).toBeTruthy();
    // F-SHELL-4: the rail: Home at the head, the work, the foot; they stay with nothing loaded; the theme under them
    const labels = railLabels(m.el);
    expect(labels.slice(0, 6)).toEqual(['Home', 'Scene', 'Selection', 'State tree', 'Snapshots', 'Animation']);
    const foot = ['History', 'Settings', 'Help'].map((l) => labels.indexOf(l));
    expect(foot.every((i, k) => i > labels.indexOf('Snapshots') && (k === 0 || i > foot[k - 1]))).toBe(true);
    expect(labels.indexOf('Theme')).toBeGreaterThan(labels.indexOf('Help'));
    expect(plugin.models.scene.roots.value).toHaveLength(0);
    // F-SHELL-1: the canvas fills the main area, panels dock beside it, the chrome comes with what it acts on
    const main = m.el.querySelector('[data-msui-shell-main]')!;
    expect(main.querySelector('[data-struct-canvas]')).toBeTruthy();
    await run('view.open', { view: 'scene' });
    flush();
    // docked, never floating over the canvas
    expect(m.viewer.shell.layout.value.windows).toHaveLength(0);
    expect(findView(m.viewer.shell.layout.value, 'core.tab.scene')?.window).toBeUndefined();
    // empty: no toolbar
    expect(main.querySelector('[role="toolbar"]')).toBeNull();
    // Home says nothing about the session while nothing is loaded, and what is loaded once something is
    await run('view.open', { view: 'home' });
    flush();
    const home = () => m.el.querySelector('[data-msui-view="core.tab.home"]')!;
    expect(home().querySelector('[data-home-session]')).toBeNull();
    expect(home().querySelectorAll('[data-well]').length).toBeGreaterThan(0);
    await load1cbs(plugin);
    flush();
    // loaded: the pill, and Home's session line
    expect(main.querySelector('[role="toolbar"]')).toBeTruthy();
    expect(home().querySelector('[data-home-session]')?.textContent).toContain('1CBS');
  });

  it("F-SHELL-2: one tabbed panel; the open tab's rail button folds it; moving between views is a command", async () => {
    const m = await mountViewer(plugin);
    close = m.close;
    expect((await run('view.open', { view: 'core.tab.scene' })).ok).toBe(true);
    flush();
    const group = findView(m.viewer.shell.layout.value, 'core.tab.scene')!.group;
    expect(group.active).toBe('core.tab.scene');
    expect(group.fold).toBeUndefined();
    m.el.querySelector<HTMLButtonElement>('nav button[aria-label="Scene"]')!.click();
    flush();
    expect(findView(m.viewer.shell.layout.value, 'core.tab.scene')!.group.fold?.by).toBe('person');
    // an unknown view is refused with its code
    const r = await plugin.commands.run('view.open', { view: 'nope' });
    expect(r).toMatchObject({ ok: false, detail: { code: 'struct.viewer.unknown-view' } });
  });

  it('F-SHELL-5: hide a tab, ask for it and it shows; reset layout brings every tab back', async () => {
    const m = await mountViewer(plugin);
    close = m.close;
    await run('view.open', { view: 'selection' });
    m.viewer.shell.close('core.tab.selection');
    flush();
    expect(m.viewer.shell.hiddenViews.value).toContain('core.tab.selection');
    expect(railLabels(m.el)).not.toContain('Selection');
    await run('view.open', { view: 'selection' });
    flush();
    expect(railLabels(m.el)).toContain('Selection');
    m.viewer.shell.close('core.tab.snapshots');
    expect((await run('view.reset-layout')).ok).toBe(true);
    flush();
    // nothing the person hid; the on-demand panels (Story, a plot) hidden until asked for (shell §2, hidden views)
    const shell = m.viewer.shell;
    expect(shell.hiddenViews.value.filter((id) => !shell.view(id)?.onDemand)).toHaveLength(0);
  });

  it("view.back, view.reset-layout and view.undo-layout are the shell's: its titles and icons; a reset the shell's layout undo takes back", async () => {
    const m = await mountViewer(plugin);
    close = m.close;
    const shell = m.viewer.shell;
    const labels = shell.labels;
    expect(plugin.commands.get('view.back')).toMatchObject({ title: labels.backTitle, icon: 'chevron-left' });
    expect(plugin.commands.get('view.reset-layout')).toMatchObject({
      title: labels.resetLayoutTitle,
      icon: 'list-restart',
    });
    shell.close('core.tab.snapshots');
    const r = await plugin.commands.run('view.reset-layout', {}, { origin: 'person' });
    expect(r).toMatchObject({ ok: true, message: labels.layoutResetMessage });
    expect(shell.hiddenViews.value).not.toContain('core.tab.snapshots');
    // the person's reset is one layout step back (ui shell §2, Resets): the shell's view.undo-layout, its title and key
    expect(plugin.commands.get('view.undo-layout')).toMatchObject({
      title: labels.undoLayout,
      shortcut: { key: 'z', mod: true, alt: true },
    });
    expect(await plugin.commands.run('view.undo-layout', {}, { origin: 'person' })).toMatchObject({
      ok: true,
      message: labels.layoutUndoneMessage,
    });
    expect(shell.hiddenViews.value).toContain('core.tab.snapshots');
    // its key on the viewer runs it, no other command (mod+Z is History's undo): reset again, the key takes it back
    expect(plugin.commands.shortcuts(plugin.commands.get('view.undo-layout')!)).toEqual([
      { key: 'z', mod: true, alt: true },
    ]);
    await plugin.commands.run('view.reset-layout', {}, { origin: 'person' });
    expect(shell.hiddenViews.value).not.toContain('core.tab.snapshots');
    const root = m.el.querySelector<HTMLElement>('.msui-root')!;
    key(root, 'z', isMac() ? { metaKey: true, altKey: true } : { ctrlKey: true, altKey: true });
    await m.viewer.settle();
    expect(shell.hiddenViews.value).toContain('core.tab.snapshots');
    // nothing to go back to: refused with its reason, the command's `when`
    expect(plugin.commands.get('view.back')!.when?.({} as never)).toBe(labels.noBack);
  });

  it('F-SHELL-6: every side panel docks as Scene does: on the rail while open, another panel over it keeps it, ✕ back', async () => {
    const m = await mountViewer(plugin);
    close = m.close;
    const shell = m.viewer.shell;
    await run('view.open', { view: 'snapshots' });
    await run('view.open', { view: 'story' });
    await microtasks();
    flush();
    // docked in the panel (no card layer), on the rail while open
    expect(shell.card.value).toBeUndefined();
    expect(viewOpen(shell.layout.value, 'core.card.story')).toBe(true);
    expect(railLabels(m.el)).toContain('Story');
    // another panel over it leaves it open on the rail; its button shows it again
    await run('view.open', { view: 'settings' });
    flush();
    expect(shell.shows('core.card.story')).toBe(true);
    await run('view.open', { view: 'story' });
    // ✕ hides it: the panel it was opened over shows again, the rail without it
    m.el
      .querySelector<HTMLButtonElement>('[data-msui-view="core.card.story"] header button[aria-label^="Close"]')!
      .click();
    flush();
    expect(shell.shows('core.card.story')).toBe(false);
    expect(viewOpen(shell.layout.value, 'core.tab.settings')).toBe(true);
    expect(railLabels(m.el)).not.toContain('Story');
  });

  it("Export is a tab in the panel's place, the panels' width: the rail, the toolbar's button, mod+E, the canvas menu", async () => {
    const m = await mountViewer(plugin);
    close = m.close;
    expect(railLabels(m.el)).toContain('Export');
    expect((await run('view.export')).ok).toBe(true);
    await microtasks();
    // the tab asked for its chunk as it mounted: awaited here, never left pending when the file ends
    await loadExportPanel();
    expect(findView(m.viewer.shell.layout.value, 'core.tab.export')).toBeTruthy();
    expect(m.viewer.shell.card.value).toBeUndefined();
    expect(plugin.commands.get('view.export')?.shortcut).toEqual({ key: 'e', mod: true });
    expect(m.viewer.spec.cards).not.toContain('core.card.export');
  });

  it("the kept layout's write never outlives a settle or the viewer: settle and dispose write what is pending", async () => {
    const due = new Map<number, () => void>();
    let seq = 0;
    const timers = {
      setTimeout: (fn: () => void) => (due.set(++seq, fn), seq),
      clearTimeout: (id: unknown) => void due.delete(id as number),
    };
    const writes: unknown[] = [];
    const sub = plugin.events.command.subscribe((e) => {
      if (e.id === 'settings.set' && (e.args as { area?: string }).area === 'layout') writes.push(e.args);
    });
    try {
      const m = await mountViewer(plugin, undefined, { timers });
      close = m.close;
      // the shared timers hold the status's and the tasks' too: what is left runs no layout write after a settle
      const fire = () => {
        const fns = [...due.values()];
        due.clear();
        for (const f of fns) f();
      };
      await run('view.open', { view: 'export' });
      expect(writes).toHaveLength(0);
      await m.viewer.settle();
      expect(writes).toHaveLength(1);
      fire();
      await microtasks();
      expect(writes).toHaveLength(1);
      await run('view.open', { view: 'scene' });
      await m.close();
      close = undefined;
      expect(writes).toHaveLength(2);
      fire();
      await microtasks();
      expect(writes).toHaveLength(2);
    } finally {
      sub.unsubscribe();
    }
  });

  it('F-SHELL-7: Escape closes the innermost thing, one per press', async () => {
    const m = await mountViewer(plugin);
    close = m.close;
    await run('view.expand', { on: true });
    await run('view.open-commands');
    await microtasks();
    expect(m.viewer.menu.opened.value).toBeDefined();
    expect(m.viewer.shell.expanded.value).toBe(true);
    key(document.body, 'Escape');
    await microtasks();
    expect(m.viewer.menu.opened.value).toBeUndefined();
    expect(m.viewer.shell.expanded.value).toBe(true);
    key(m.el.querySelector('[data-msui-shell-main]')!, 'Escape');
    await microtasks();
    expect(m.viewer.shell.expanded.value).toBe(false);
  });

  it('F-SHELL-8: Expand hides the panels; Fullscreen greyed with the reason where the page cannot', async () => {
    const m = await mountViewer(plugin);
    close = m.close;
    expect((await run('view.expand')).ok).toBe(true);
    expect(m.viewer.shell.expanded.value).toBe(true);
    await run('view.expand', { on: false });
    expect(m.viewer.shell.expanded.value).toBe(false);
    const available = m.viewer.shell.fullscreenAvailable.value;
    const r = await plugin.commands.run('view.fullscreen', {});
    if (available === true) expect(r.ok).toBe(true);
    else expect(r).toMatchObject({ ok: false, code: 'blocked', message: available });
  });

  it("F-SHELL-9: compact below 720 px of the viewer's own width (configurable); embedded only by option", async () => {
    const m = await mountViewer(plugin);
    close = m.close;
    m.viewer.shell.setWidth(700);
    expect(m.viewer.shell.mode.value).toBe('compact');
    m.viewer.shell.setWidth(900);
    expect(m.viewer.shell.mode.value).toBe('desktop');
    await m.close();
    const n = await mountViewer(plugin, {
      ...DefaultStructViewerSpec(),
      layout: { ...DefaultStructViewerSpec().layout, compactBelowPx: 1000 },
    });
    close = n.close;
    n.viewer.shell.setWidth(900);
    expect(n.viewer.shell.mode.value).toBe('compact');
    await n.close();
    const e = await mountViewer(plugin, { ...DefaultStructViewerSpec(), layout: { mode: 'embedded' } });
    close = e.close;
    e.viewer.shell.setWidth(300);
    expect(e.viewer.shell.mode.value).toBe('embedded');
    // a person's controls never take it out of embedded (the host's choice); the panel's state still changes
    expect(await run('view.set-layout', { controls: 'desktop' })).toMatchObject({
      ok: false,
      detail: { code: 'struct.viewer.embedded-layout' },
    });
    expect(e.viewer.shell.modeOption.value).toBe('embedded');
    expect((await run('view.set-layout', { panel: 'full' })).ok).toBe(true);
    expect(e.viewer.shell.mode.value).toBe('embedded');
  });

  it('the button that brings a hidden rail back is Home’s icon, the app’s own mark where the tabs omit Home', async () => {
    const d = DefaultStructViewerSpec();
    const mark = async (spec: typeof d) => {
      const m = await mountViewer(plugin, spec);
      close = m.close;
      await run('view.show-tabs', { on: false });
      flush();
      const drawn = m.el.querySelector('[data-rail-toggle] svg')?.innerHTML;
      await run('view.show-tabs', { on: true });
      await m.close();
      close = undefined;
      return drawn;
    };
    const of = (name: IconName) => Icon({ name }).innerHTML;
    expect(await mark(d)).toBe(of('molstar'));
    expect(await mark({ ...d, tabs: ['core.tab.scene', 'core.tab.settings'] })).toBe(of('molstar'));
    // a host's own icon for Home stays its mark
    expect(await mark({ ...d, overrides: { 'core.tab.home': { icon: 'house' } } })).toBe(of('house'));
  });

  it('the kept layout: a hidden tab stays hidden in the next viewer over the plugin; embedded keeps nothing', async () => {
    const a = await mountViewer(plugin);
    a.viewer.shell.close('core.tab.snapshots');
    await a.close();
    expect((plugin.models.settings.group('layout').value as { shell?: unknown }).shell).toBeDefined();
    const b = await mountViewer(plugin);
    expect(b.viewer.shell.hiddenViews.value).toContain('core.tab.snapshots');
    await b.close();
    const e = await mountViewer(plugin, { ...DefaultStructViewerSpec(), layout: { mode: 'embedded' } });
    const before = plugin.models.settings.group('layout').value;
    e.viewer.shell.show('core.tab.snapshots');
    await e.close();
    expect(plugin.models.settings.group('layout').value).toBe(before);
  });
});
