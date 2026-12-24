/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { Icon } from '../../components/icon/icon.js';
import { flush } from '../../dom/index.js';
import { flushAnnouncements } from '../../dom/announce.js';
import { announcerRegion } from '../../testing/announcer.js';
import { accessibleName, axeViolations } from '../../testing/axe.js';
import { stubPointerCapture } from '../../testing/gestures.js';
import { findView, railGroup, rightColumn } from '../layout.js';
import { key, microtasks, mountShell, probeView } from './fixture.js';
import { hover } from '../../testing/gestures.js';

/** An icon's drawn markup (what a button's svg holds). */
const glyph = (name: 'panel-right-close' | 'panel-left-close' | 'eye-off') => (Icon({ name }) as SVGElement).innerHTML;

beforeAll(() => stubPointerCapture());

afterEach(() => {
  document.body.innerHTML = '';
});

const menu = () => document.querySelector('[role="menu"]');
const menuItem = (label: string) =>
  [...document.querySelectorAll<HTMLElement>('[role="menuitem"]')].find((m) => m.textContent?.includes(label));

describe('ShellView: the rail', () => {
  const views = () => [
    probeView('home', { place: 'head', order: 0 }),
    probeView('layers', { order: 1 }),
    probeView('inspect', { order: 2 }),
    probeView('help', { place: 'foot', order: 3 }),
  ];

  it('shows the rail group’s views as tabs in head, strip, foot order', () => {
    const m = mountShell(views());
    const tabs = m.qa('nav [role="tab"]').map((b) => b.getAttribute('aria-label'));
    expect(tabs).toEqual(['Home', 'Layers', 'Inspect', 'Help']);
    const lists = m.qa('nav [role="tablist"]').map((l) => l.getAttribute('data-rail-section'));
    expect(lists).toEqual(['head', 'strip', 'foot']);
    m.dispose();
  });

  it('a press opens the group, a press on the open view folds it (the column hides, the rail stays)', () => {
    const m = mountShell(views());
    // Registered views are placed, not opened.
    expect(m.groupNode('right')?.getAttribute('data-shown')).toBe('false');
    expect(m.railButton('Layers')?.getAttribute('aria-selected')).toBe('false');
    m.railButton('Layers')!.click();
    flush();
    expect(m.groupNode('right')?.hasAttribute('data-shown')).toBe(false);
    expect(m.frame('layers')).not.toBeNull();
    expect(m.railButton('Layers')?.getAttribute('aria-selected')).toBe('true');
    expect(m.railButton('Home')?.getAttribute('aria-selected')).toBe('false');
    m.railButton('Inspect')!.click();
    flush();
    expect(m.frame('inspect')).not.toBeNull();
    expect(m.frame('layers')).toBeNull();
    expect(m.railButton('Inspect')?.getAttribute('aria-selected')).toBe('true');
    m.railButton('Inspect')!.click();
    flush();
    expect(m.groupNode('right')?.getAttribute('data-shown')).toBe('false');
    expect(m.rail()).not.toBeNull();
    expect(m.railButton('Inspect')?.getAttribute('aria-selected')).toBe('false');
    m.dispose();
  });

  it('a view replacing another in the group shows at once, never fading in (shell §3.8: a load holds the frames)', () => {
    const m = mountShell(views());
    m.railButton('Layers')!.click();
    flush();
    m.railButton('Inspect')!.click();
    flush();
    // a fade from transparent stays part-way while a load's first draw holds the frames: the panel reads as dimmed
    expect(m.frame('inspect')).not.toBeNull();
    expect(m.frame('inspect')!.hasAttribute('data-reveal')).toBe(false);
    expect(m.qa('[data-group] [data-reveal="fade"]')).toEqual([]);
    m.dispose();
  });

  it('Shift+F10 and the context menu open the rail menu: Hide, Put back, Reset layout', () => {
    const m = mountShell(views());
    key(m.railButton('Layers')!, 'F10', { shiftKey: true });
    expect(menu()).not.toBeNull();
    menuItem('Hide')!.click();
    flush();
    expect(m.railButton('Layers')).toBeNull();
    expect(m.shell.layout.value.hidden).toEqual(['layers']);
    m.railButton('Home')!.dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true }));
    flush();
    expect(menuItem('Put back Layers')).toBeDefined();
    menuItem('Put back Layers')!.click();
    flush();
    expect(m.railButton('Layers')).not.toBeNull();
    expect(m.frame('layers')).not.toBeNull();
    m.shell.close('inspect');
    flush();
    key(m.railButton('Home')!, 'ContextMenu');
    menuItem('Reset layout')!.click();
    flush();
    expect(m.railButton('Inspect')).not.toBeNull();
    expect(m.shell.layout.value.hidden).toEqual([]);
    m.dispose();
  });

  it('runs rail items, shows their pressed state, and puts the overflow under More', () => {
    const run = vi.fn();
    const pressed = new State(false);
    const m = mountShell(views());
    m.shell.registerRailItems([{ id: 'theme', icon: 'sun', label: 'Theme', on: pressed, run }]);
    flush();
    const theme = m.railButton('Theme')!;
    theme.click();
    expect(run).toHaveBeenCalledWith(theme);
    expect(theme.getAttribute('aria-pressed')).toBe('false');
    pressed.set(true);
    flush();
    expect(theme.getAttribute('aria-pressed')).toBe('true');
    m.dispose();
  });

  it('a rail item’s caption: a key is its shortcut drawn as a hint, its name its action; words are in its name (styles §10)', async () => {
    const m = mountShell(views());
    m.shell.registerRailItems([
      { id: 'theme', icon: 'sun', label: 'Theme', caption: '⌘T', run: () => {} },
      { id: 'find', icon: 'search', label: 'Search commands', caption: 'Ctrl+K', run: () => {} },
      { id: 'jobs', icon: 'box', label: 'Jobs', caption: '3 running', run: () => {} },
    ]);
    flush();
    const theme = m.q<HTMLButtonElement>('nav button[aria-label="Theme"]')!;
    // the key a hint, no text of the button's: the visible words are the name's
    expect(theme.textContent).toBe('');
    expect(theme.querySelector('[data-key-hint]')!.getAttribute('data-key-hint')).toBe('⌘T');
    expect(accessibleName(theme)).toBe('Theme');
    expect(theme.getAttribute('aria-keyshortcuts')).toBe('Meta+T');
    const find = m.q<HTMLButtonElement>('nav button[aria-label="Search commands"]')!;
    expect(find.getAttribute('aria-keyshortcuts')).toBe('Control+K');
    expect(find.querySelector('[data-key-hint]')!.getAttribute('data-key-hint')).toBe('Ctrl+K');
    expect(await axeViolations(m.q('nav')!)).toBe('');
    const jobs = m.q<HTMLButtonElement>('nav button[data-tip="Jobs"]')!;
    expect(accessibleName(jobs)).toBe('3 running, Jobs');
    expect(jobs.hasAttribute('aria-keyshortcuts')).toBe(false);
    m.dispose();
  });

  it('a rail item with a menu opens it on a press (not on hover), read as it opens; a choice picks', () => {
    const theme = new State('light');
    const m = mountShell(views());
    m.shell.registerRailItems([
      {
        id: 'theme',
        icon: 'sun-moon',
        label: 'Theme',
        menu: () =>
          ['light', 'dark'].map((id) => ({
            id,
            label: id,
            choice: true,
            on: theme.value === id,
            run: () => theme.set(id),
          })),
      },
    ]);
    flush();
    const button = m.railButton('Theme')!;
    expect(button.getAttribute('aria-haspopup')).toBe('menu');
    hover(button);
    expect(document.querySelector('[role="menu"]')).toBeNull();
    button.click();
    const rows = [...document.querySelectorAll<HTMLElement>('[role="menuitemradio"]')];
    expect(rows.map((r) => r.getAttribute('aria-checked'))).toEqual(['true', 'false']);
    expect(button.getAttribute('aria-expanded')).toBe('true');
    rows[1].click();
    expect(theme.value).toBe('dark');
    expect(button.hasAttribute('aria-expanded')).toBe(false);
    // Opened again: it reads the choice anew.
    button.click();
    expect(document.querySelector('[aria-checked="true"]')?.textContent).toContain('dark');
    // Closed before the shell goes: an open menu's listeners would outlive the test (files share a worker).
    key(document.activeElement!, 'Escape');
    expect(document.querySelector('[role="menu"]')).toBeNull();
    m.dispose();
  });

  it('the rail’s sections are named for people: its views and its tools (not their internal sections)', () => {
    const m = mountShell(views(), { labels: { railViews: 'Vues', railTools: 'Outils' } });
    m.shell.registerRailItems([{ id: 'theme', icon: 'sun', label: 'Theme', run: () => {} }]);
    flush();
    const names = [...m.rail()!.querySelectorAll('[role="tablist"], [role="group"]')].map((e) =>
      e.getAttribute('aria-label'),
    );
    expect(new Set(names)).toEqual(new Set(['Vues', 'Outils']));
    m.dispose();
  });

  it('a visible flag removes and restores a view’s rail button', () => {
    const shown = new State(false);
    const m = mountShell([...views(), probeView('kin', { visible: shown, order: 1.5 })]);
    expect(m.railButton('Kin')).toBeNull();
    shown.set(true);
    flush();
    const tabs = m.qa('nav [role="tab"]').map((b) => b.getAttribute('aria-label'));
    expect(tabs).toEqual(['Home', 'Layers', 'Kin', 'Inspect', 'Help']);
    m.railButton('Kin')!.click();
    flush();
    expect(m.frame('kin')).not.toBeNull();
    shown.set(false);
    flush();
    expect(m.railButton('Kin')).toBeNull();
    expect(m.frame('kin')).toBeNull();
    m.dispose();
  });
});

describe('ShellView: views keep their state', () => {
  it('an input’s value survives float and dock back; the body is paused while not shown; leaving disposes it', async () => {
    const a = probeView('layers');
    const b = probeView('inspect');
    const m = mountShell([a, b]);
    m.shell.show('layers');
    flush();
    const input = m.q<HTMLInputElement>('[data-input="layers"]')!;
    input.value = 'typed';
    expect(a.probe.scope?.active).toBe(true);
    m.shell.float('layers');
    flush();
    expect(m.win('layers')).not.toBeNull();
    expect(m.q<HTMLInputElement>('[data-input="layers"]')).toBe(input);
    expect(input.value).toBe('typed');
    m.shell.dock('layers');
    flush();
    expect(m.win('layers')).toBeNull();
    expect(m.q<HTMLInputElement>('[data-input="layers"]')).toBe(input);
    expect(a.probe.mounts).toBe(1);
    // Another view in its group: kept, paused, out of the document.
    m.shell.show('inspect');
    flush();
    expect(input.isConnected).toBe(false);
    expect(a.probe.scope?.active).toBe(false);
    m.shell.show('layers');
    flush();
    expect(input.isConnected).toBe(true);
    expect(a.probe.scope?.active).toBe(true);
    expect(input.value).toBe('typed');
    // Folded: paused.
    m.shell.select('layers');
    flush();
    expect(a.probe.scope?.active).toBe(false);
    expect(a.probe.cleanups).toBe(0);
    m.dispose();
    expect(a.probe.cleanups).toBe(1);
    await microtasks();
  });

  it('a view leaving the layout (an instance closed) is disposed', () => {
    const plot = probeView('plot', { instances: 'many', home: 'float' });
    const m = mountShell([plot]);
    m.shell.show('plot', { key: 'x' });
    flush();
    expect(m.win('plot#x')).not.toBeNull();
    expect(plot.probe.mounts).toBe(1);
    m.shell.close('plot#x');
    flush();
    expect(m.win('plot#x')).toBeNull();
    expect(plot.probe.cleanups).toBe(1);
    expect(findView(m.shell.layout.value, 'plot#x')).toBeUndefined();
    m.dispose();
  });

  it('an unregistered view’s body goes', () => {
    const a = probeView('layers');
    const extra = probeView('extra');
    const m = mountShell([a]);
    const undo = m.shell.registerViews([extra.def]);
    m.shell.show('extra');
    flush();
    expect(extra.probe.mounts).toBe(1);
    undo();
    flush();
    expect(m.frame('extra')).toBeNull();
    expect(extra.probe.cleanups).toBe(1);
    expect(railGroup(m.shell.layout.value)?.views).toContain('extra');
    m.dispose();
  });
});

describe('ShellView: the defaults (no ⋯, ✕ closes, the rail hides)', () => {
  const views = () => [probeView('home', { place: 'head', order: 0 }), probeView('layers', { order: 1 })];

  it('a right-click on a header’s "⋯" whose menu is open: that closes, the header’s own opens', () => {
    const m = mountShell(views(), { moves: 'all' }, { viewMenu: true });
    m.shell.show('layers');
    flush();
    const more = m.frame('layers')!.querySelector<HTMLElement>('header [aria-haspopup="menu"]')!;
    more.click();
    expect(document.querySelectorAll('[role="menu"]')).toHaveLength(1);
    more.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true, cancelable: true, button: 2 }));
    more.dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true, button: 2 }));
    expect(document.querySelectorAll('[role="menu"]')).toHaveLength(1);
    expect(more.hasAttribute('aria-expanded')).toBe(false);
    document
      .querySelector<HTMLElement>('[role="menu"]')
      ?.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    flush();
  });

  it('a docked view has ✕ (it hides the view where it is) and no ⋯; its header’s right-click is the layout menu', () => {
    const m = mountShell(views(), { moves: 'all' }, { viewMenu: false });
    m.shell.show('layers');
    flush();
    const frame = m.frame('layers')!;
    expect(frame.querySelector('[aria-haspopup="menu"]')).toBeNull();
    frame.querySelector('header')!.dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true }));
    expect(menuItem('Float')).toBeDefined();
    document
      .querySelector<HTMLElement>('[role="menu"]')
      ?.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    flush();
    const close = [...frame.querySelectorAll('button')].find((b) => b.getAttribute('aria-label') === 'Close Layers');
    close!.click();
    flush();
    // the rail's group too (docking L2, one close rule): ✕ hides its open view, never folds; the column stays
    expect(m.shell.layout.value.hidden).toEqual(['layers']);
    expect(railGroup(m.shell.layout.value)).toMatchObject({ active: 'home' });
    expect(railGroup(m.shell.layout.value)!.fold).toBeUndefined();
    expect(m.groupNode('right')!.getAttribute('data-shown')).not.toBe('false');
    expect(m.frame('home')).not.toBeNull();
    expect(m.railButton('Layers')).toBeNull();
    // Put back: in its place
    m.shell.show('layers');
    flush();
    expect(findView(m.shell.layout.value, 'layers')!.group.id).toBe('right');
    expect(m.frame('layers')).not.toBeNull();
    m.dispose();
  });

  it('the layout rows show only for a view the person may move, and none while the layout is locked', () => {
    const m = mountShell([
      probeView('home', { place: 'head', order: 0 }),
      probeView('layers', { order: 1 }),
      probeView('notes', { order: 2, home: 'left', moves: true }),
    ]);
    m.shell.show('layers');
    m.shell.show('notes');
    flush();
    const rows = (ref: string) => {
      m.frame(ref)!
        .querySelector('header')!
        .dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true }));
      const labels = [...document.querySelectorAll('[role="menuitem"]')].map((i) => i.textContent?.trim());
      menu()?.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
      flush();
      return labels;
    };
    // a fixed view (the default `chosen`): its fold, visibility and the reset only
    expect(rows('layers')).toEqual(['Fold', 'Remove from layout', 'Reset layout']);
    // a chosen view: its layout rows
    expect(rows('notes')).toEqual(
      expect.arrayContaining(['Fold', 'Move to', 'Float', 'Dock right', 'Remove from layout']),
    );
    // locked: no layout row, no reset (folding and hiding are visibility); a chosen view says why, one greyed row
    m.shell.locked.set(true);
    expect(rows('notes')).toEqual(['Fold', 'Remove from layout', 'The layout is locked']);
    // a fixed view is the app's frame: silent
    expect(rows('layers')).toEqual(['Fold', 'Remove from layout']);
    m.dispose();
  });

  it('the rail’s Hide hides it and the docked column; the star shows them again', () => {
    const m = mountShell(views(), {}, { viewMenu: false });
    m.shell.show('home');
    flush();
    m.q<HTMLButtonElement>('nav button[data-tip^="Hide"]')!.click();
    flush();
    expect(m.shell.railShown.value).toBe(false);
    expect(m.rail()).toBeNull();
    m.q<HTMLButtonElement>('[data-msui-shell-main] button')!.click();
    flush();
    expect(m.shell.railShown.value).toBe(true);
    m.dispose();
  });

  it('the rail’s Hide is no fold: a panel closing toward the rail’s side, and its tip names what it hides (§3.2)', () => {
    const m = mountShell(views(), {}, { viewMenu: false });
    m.shell.show('home');
    flush();
    const hide = m.q<HTMLButtonElement>('nav button[data-tip^="Hide"]')!;
    const fold = m.frame('home')?.querySelector<HTMLElement>('[aria-label="Fold Home"]');
    expect(hide).toBeTruthy();
    expect(fold).toBeTruthy();
    expect(hide.querySelector('svg')!.innerHTML).not.toBe(fold!.querySelector('svg')!.innerHTML);
    // a panel closing toward the rail's side (the shell's right edge), not the eye-off of a thing's visibility
    expect(hide.querySelector('svg')!.innerHTML).toBe(glyph('panel-right-close'));
    expect(hide.querySelector('svg')!.innerHTML).not.toBe(glyph('eye-off'));
    // what it hides: the rail and the views beside it (the fold hides one column)
    expect(hide.getAttribute('data-tip')).toMatch(/rail/i);
    expect(hide.getAttribute('data-tip')).toBe(hide.getAttribute('aria-label'));
    m.dispose();
  });

  it('the rail’s Hide and its menu’s Hide the rail draw one icon, toward the rail’s side: the left in a right-to-left page', async () => {
    const hideIcon = (m: ReturnType<typeof mountShell>) => m.q('nav button[data-tip^="Hide"] svg')!.innerHTML;
    const rowIcon = (m: ReturnType<typeof mountShell>) => {
      m.railButton('Home')!.dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true }));
      flush();
      const svg = menuItem(m.shell.labels.hideRail)!.querySelector('svg')!.innerHTML;
      key(menu()!, 'Escape');
      flush();
      return svg;
    };
    for (const dir of ['ltr', 'rtl'] as const) {
      document.documentElement.setAttribute('dir', dir);
      try {
        const m = mountShell(views(), {}, { viewMenu: false });
        m.shell.show('home');
        await microtasks();
        flush();
        const icon = glyph(dir === 'rtl' ? 'panel-left-close' : 'panel-right-close');
        expect(hideIcon(m), dir).toBe(icon);
        expect(rowIcon(m), dir).toBe(icon);
        m.dispose();
      } finally {
        document.documentElement.removeAttribute('dir');
      }
    }
  });

  it('the person’s ✕ and Remove from layout say "<title> hidden" in the polite status, with the way back; the app’s close is silent', () => {
    const m = mountShell([...views(), probeView('inspect', { order: 2 })], {}, { viewMenu: false });
    m.shell.show('inspect');
    flush();
    // the announcer's words (dom §7)
    const said = () => {
      flushAnnouncements();
      return announcerRegion()?.textContent ?? '';
    };
    expect(said()).toBe('');
    m.shell.close('inspect');
    flush();
    expect(said()).toBe('');
    m.shell.show('layers');
    flush();
    m.frame('layers')!.querySelector<HTMLElement>('[aria-label="Close Layers"]')!.click();
    flush();
    expect(said()).toBe('Layers hidden. Put back from ⋯');
    m.shell.show('inspect');
    m.shell.close('inspect', { by: 'person' });
    flush();
    expect(said()).toBe('Inspect hidden. Put back from ⋯');
    m.dispose();
  });

  it('without `railToggle` the rail has no Hide', () => {
    const m = mountShell(views(), {}, { railToggle: false });
    expect(m.q('nav button[data-tip^="Hide"]')).toBeNull();
    m.dispose();
  });
});

describe('ShellView: where the focus goes when a layer opens', () => {
  it('a modal focuses the first control of its content, not its header’s ✕', async () => {
    const m = mountShell([probeView('home'), probeView('confirm', { home: 'modal' })], {}, { viewMenu: false });
    m.shell.show('confirm');
    flush();
    await microtasks();
    expect(document.activeElement?.getAttribute('data-input')).toBe('confirm');
    m.dispose();
  });

  it('a card opened by a press (not the keyboard) focuses itself, not a control', async () => {
    const m = mountShell([probeView('home'), probeView('export', { home: 'card' })]);
    m.shell.show('export');
    flush();
    await microtasks();
    expect(document.activeElement?.hasAttribute('data-card')).toBe(true);
    m.dispose();
  });
});

describe('ShellView: a split column never strands its views', () => {
  const views = () => [
    probeView('home', { place: 'head', order: 0 }),
    probeView('layers', { order: 1 }),
    probeView('inspect', { order: 2 }),
    probeView('settings', { order: 3 }),
  ];
  const closeOf = (frame: Element, title: string) =>
    [...frame.querySelectorAll('button')].find((b) => b.getAttribute('aria-label') === `Close ${title}`)!;

  it('✕ on the lower group hides its open view there: the group shows its next one, the rail’s keeps what it showed', () => {
    const m = mountShell(views(), {}, { viewMenu: false });
    m.shell.show('layers');
    m.shell.splitBelow('inspect');
    const lower = findView(m.shell.layout.value, 'inspect')!.group.id;
    m.shell.move('settings', { kind: 'tab', group: lower });
    flush();
    closeOf(m.frame('settings')!, 'Settings').click();
    flush();
    // one close rule (docking L2): hidden in its place, nothing moved into the rail's group
    const rail = railGroup(m.shell.layout.value)!;
    expect(rail.views).toEqual(['home', 'layers']);
    expect(rail.active).toBe('layers');
    expect(findView(m.shell.layout.value, 'settings')!.group.id).toBe(lower);
    expect(m.frame('inspect')).not.toBeNull();
    // its last view closed: a hidden place, drawing nothing; the column stays
    closeOf(m.frame('inspect')!, 'Inspect').click();
    flush();
    expect(m.groupNode(lower)!.getAttribute('data-shown')).toBe('false');
    expect(m.frame('layers')).not.toBeNull();
    m.dispose();
  });

  it('with the rail’s group folded, a folded lower group does not show alone: the column closes to the rail', () => {
    const m = mountShell(views(), {}, { viewMenu: false });
    m.shell.show('layers');
    m.shell.splitBelow('inspect');
    flush();
    const lower = findView(m.shell.layout.value, 'inspect')!.group.id;
    m.shell.fold(lower);
    m.shell.fold('right');
    flush();
    expect(m.groupNode(lower)?.getAttribute('data-shown')).toBe('false');
    expect(m.groupNode('right')?.getAttribute('data-shown')).toBe('false');
    expect(m.rail()).not.toBeNull();
    // A rail button opens its view again.
    m.railButton('Layers')!.click();
    flush();
    expect(m.frame('layers')).not.toBeNull();
    m.dispose();
  });
});

describe('ShellView: what a folded group draws (shell §3.3)', () => {
  const views = () => [
    probeView('home', { place: 'head', order: 0 }),
    probeView('layers', { order: 1 }),
    probeView('inspect', { order: 2 }),
    probeView('settings', { order: 3 }),
  ];
  const split = () => {
    const m = mountShell(views(), {}, { viewMenu: false });
    m.shell.show('layers');
    m.shell.splitBelow('inspect');
    flush();
    return { m, lower: findView(m.shell.layout.value, 'inspect')!.group.id };
  };

  it('the right column folds into the rail: nothing of it beside the rail, the rail’s buttons its views', () => {
    const { m, lower } = split();
    expect(m.railButton('Inspect')).toBeNull();
    m.shell.fold('right');
    flush();
    const column = rightColumn(m.shell.layout.value)!;
    expect(m.q(`[data-node="${column.id}"]`)!.getAttribute('data-shown')).toBe('false');
    expect(m.groupNode(lower)!.getAttribute('data-shown')).toBe('false');
    // the rail's only: the lower group's views join its buttons (never a strip beside it)
    const tabs = m.qa('nav [role="tab"]').map((b) => b.getAttribute('aria-label'));
    expect(tabs).toEqual(['Home', 'Layers', 'Settings', 'Inspect']);
    m.railButton('Inspect')!.click();
    flush();
    expect(railGroup(m.shell.layout.value)!.fold).toBeUndefined();
    expect(m.groupNode(lower)!.getAttribute('data-shown')).not.toBe('false');
    expect(m.frame('inspect')).not.toBeNull();
    // open, the lower group's views are its own tabs again, not the rail's
    expect(m.railButton('Inspect')).toBeNull();
    m.dispose();
  });

  it('a lower group folds to its header inside the column; a press on the header unfolds it', () => {
    const { m, lower } = split();
    m.shell.fold(lower);
    flush();
    const node = m.groupNode(lower)!;
    expect(node.getAttribute('data-shown')).not.toBe('false');
    expect(node.hasAttribute('data-folded')).toBe(true);
    expect(m.frame('inspect')!.querySelector('header')).not.toBeNull();
    expect(m.railButton('Inspect')).toBeNull();
    (m.frame('inspect')!.querySelector('header') as HTMLElement).click();
    flush();
    expect(findView(m.shell.layout.value, 'inspect')!.group.fold).toBeUndefined();
    expect(node.hasAttribute('data-folded')).toBe(false);
    m.dispose();
  });
});

describe('ShellView: the left column folds to its edge (shell §3.3)', () => {
  const views = () => [
    probeView('home', { place: 'head', order: 0 }),
    probeView('files', { home: 'left', order: 0 }),
    probeView('outline', { home: 'left', order: 1 }),
  ];
  const edge = (m: ReturnType<typeof mountShell>) => m.q('[data-edge="left"]');
  const edgeButtons = (m: ReturnType<typeof mountShell>) =>
    m.qa('[data-edge="left"] [data-edge-button]').map((b) => b.getAttribute('aria-label'));

  it('a group at the left folds to a strip of its views’ buttons; a button or the strip’s own part unfolds it', () => {
    const m = mountShell(views(), {}, { viewMenu: false });
    m.shell.show('files');
    flush();
    expect(edge(m)).toBeNull();
    m.shell.fold('left');
    flush();
    expect(edge(m)!.getAttribute('role')).toBe('toolbar');
    expect(edge(m)!.getAttribute('aria-orientation')).toBe('vertical');
    expect(edgeButtons(m)).toEqual(['Files', 'Outline']);
    expect(edge(m)!.querySelector('[data-edge-button]')!.getAttribute('data-tip')).toBe('Files');
    expect(m.groupNode('left')!.getAttribute('data-shown')).toBe('false');
    m.qa<HTMLButtonElement>('[data-edge="left"] [data-edge-button]')[1].click();
    flush();
    expect(edge(m)).toBeNull();
    expect(m.frame('outline')).not.toBeNull();
    expect(findView(m.shell.layout.value, 'outline')!.group.active).toBe('outline');
    m.shell.fold('left');
    flush();
    edge(m)!.click();
    flush();
    expect(edge(m)).toBeNull();
    expect(m.groupNode('left')!.getAttribute('data-shown')).not.toBe('false');
    m.dispose();
  });

  it('a column of two groups folds whole: the lower group’s views too, a hairline between the groups', () => {
    const m = mountShell(views(), {}, { viewMenu: false });
    m.shell.show('files');
    m.shell.move('outline', { kind: 'edge', home: 'left', index: 1 });
    const lower = findView(m.shell.layout.value, 'outline')!.group.id;
    expect(lower).not.toBe('left');
    m.shell.fold('left');
    flush();
    expect(m.qa('[data-edge="left"] [data-edge-group]').map((g) => g.getAttribute('data-edge-group'))).toEqual([
      'left',
      lower,
    ]);
    expect(m.groupNode(lower)!.getAttribute('data-shown')).toBe('false');
    m.qa<HTMLButtonElement>('[data-edge="left"] [data-edge-button]')[1].click();
    flush();
    expect(edge(m)).toBeNull();
    expect(m.frame('outline')).not.toBeNull();
    expect(m.frame('files')).not.toBeNull();
    m.dispose();
  });

  it('a column with nothing open (its head all hidden, its lower group folded) folds to its edge, its views there', () => {
    const m = mountShell(
      [
        probeView('home', { place: 'head', order: 0 }),
        probeView('files', { home: 'left', order: 0 }),
        probeView('outline', { home: 'left', order: 1 }),
      ],
      {},
      { viewMenu: false },
    );
    m.shell.show('files');
    m.shell.move('outline', { kind: 'edge', home: 'left', index: 1 });
    const lower = findView(m.shell.layout.value, 'outline')!.group.id;
    m.shell.fold(lower);
    m.shell.close('files');
    flush();
    expect(m.groupNode(lower)!.getAttribute('data-shown')).toBe('false');
    expect(edgeButtons(m)).toEqual(['Outline']);
    m.qa<HTMLButtonElement>('[data-edge="left"] [data-edge-button]')[0].click();
    flush();
    expect(edge(m)).toBeNull();
    expect(m.frame('outline')).not.toBeNull();
    m.dispose();
  });

  it('a press on the open tab of a group left of the main area folds it to its edge (every group folds)', () => {
    const m = mountShell(
      [
        probeView('home', { place: 'head', order: 0 }),
        probeView('layers', { order: 1 }),
        probeView('inspect', { order: 2 }),
      ],
      {},
      { viewMenu: false },
    );
    m.shell.move('layers', { kind: 'split', node: 'main', side: 'left' });
    m.shell.move('inspect', { kind: 'tab', group: findView(m.shell.layout.value, 'layers')!.group.id });
    m.shell.show('layers');
    flush();
    const id = findView(m.shell.layout.value, 'layers')!.group.id;
    const tab = m
      .qa<HTMLButtonElement>(`[data-group="${id}"] [role="tab"]`)
      .find((b) => b.getAttribute('aria-selected') === 'true')!;
    tab.click();
    flush();
    expect(m.groupNode(id)?.getAttribute('data-shown')).toBe('false');
    expect(edgeButtons(m)).toEqual(['Layers', 'Inspect']);
    m.dispose();
  });
});

describe('ShellView: the header’s order and its end (shell §3.1)', () => {
  const views = () => [probeView('home', { place: 'head', order: 0 }), probeView('layers', { order: 1 })];
  const headerButtons = (frame: Element) =>
    [...frame.querySelectorAll('header button')].map((b) => b.getAttribute('aria-label'));

  it('the title, the view’s actions, ⋯, then ✕ and the fold button last; ✕ hides, fold folds, ⋯ starts with Fold', () => {
    const m = mountShell(views(), {});
    m.shell.show('layers');
    flush();
    const frame = m.frame('layers')!;
    expect(headerButtons(frame)).toEqual(['Layers: layout', 'Close Layers', 'Fold Layers']);
    frame.querySelector<HTMLElement>('[aria-label="Layers: layout"]')!.click();
    flush();
    expect(document.querySelector('[role="menuitem"]')!.textContent?.trim()).toBe('Fold');
    menu()?.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    flush();
    frame.querySelector<HTMLElement>('[aria-label="Fold Layers"]')!.click();
    flush();
    expect(railGroup(m.shell.layout.value)!.fold).toEqual({ by: 'person' });
    expect(m.shell.layout.value.hidden).toEqual([]);
    m.shell.show('layers');
    flush();
    m.frame('layers')!.querySelector<HTMLElement>('[aria-label="Close Layers"]')!.click();
    flush();
    expect(m.shell.layout.value.hidden).toEqual(['layers']);
    expect(railGroup(m.shell.layout.value)!.fold).toBeUndefined();
    m.dispose();
  });

  it('a view with `removable: false` has no ✕, no Remove row, no Put back; the fold button stays', () => {
    const m = mountShell([probeView('layers', { order: 1, removable: false }), probeView('notes', { order: 2 })]);
    m.shell.show('layers');
    flush();
    const frame = m.frame('layers')!;
    expect(headerButtons(frame)).toEqual(['Layers: layout', 'Fold Layers']);
    frame.querySelector('header')!.dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true }));
    const rows = [...document.querySelectorAll('[role="menuitem"]')].map((i) => i.textContent?.trim());
    expect(rows).not.toContain('Remove from layout');
    menu()?.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    flush();
    m.shell.show('notes');
    flush();
    expect(headerButtons(m.frame('notes')!)).toContain('Close Notes');
    m.dispose();
  });

  it('the header ends ⋯, ✕, then the fold button, in every group; a group of one view shows both', () => {
    const m = mountShell([...views(), probeView('notes', { order: 2 })]);
    m.shell.show('layers');
    m.shell.splitBelow('notes');
    flush();
    expect(headerButtons(m.frame('layers')!)).toEqual(['Layers: layout', 'Close Layers', 'Fold Layers']);
    expect(headerButtons(m.frame('notes')!)).toEqual(['Notes: layout', 'Close Notes', 'Fold Notes']);
    const lower = findView(m.shell.layout.value, 'notes')!.group.id;
    m.frame('notes')!.querySelector<HTMLElement>('[aria-label="Fold Notes"]')!.click();
    flush();
    expect(findView(m.shell.layout.value, 'notes')!.group.fold).toEqual({ by: 'person' });
    m.frame('notes')!.querySelector<HTMLElement>('[aria-label="Unfold Notes"]')!.click();
    flush();
    expect(findView(m.shell.layout.value, 'notes')!.group.fold).toBeUndefined();
    expect(m.groupNode(lower)!.hasAttribute('data-folded')).toBe(false);
    m.dispose();
  });
});

const exactItem = (label: string) =>
  [...document.querySelectorAll<HTMLElement>('[role="menuitem"]')].find((m) => m.textContent?.trim() === label);
/** The rows under Put back ›, its flyout opened (a frame's menu), or the rows of a Put back control's menu. */
const putBackRows = () => {
  exactItem('Put back')?.click();
  flush();
  return [...document.querySelectorAll('[role="menuitem"]')]
    .map((i) => i.textContent?.trim() ?? '')
    .filter((r) => r.startsWith('Put back '));
};

describe('ShellView: Put back (shell §3.1, docking L2)', () => {
  const views = () => [
    probeView('home', { place: 'head', order: 0 }),
    probeView('layers', { order: 1 }),
    probeView('files', { home: 'left', order: 0 }),
    probeView('outline', { home: 'left', order: 1 }),
  ];
  const closeOf = (ref: string, title: string) =>
    m0(ref).querySelector<HTMLElement>(`header [aria-label="Close ${title}"]`)!;
  let m0: (ref: string) => HTMLElement;

  it('✕ hides the view in its place; the rail’s button menu puts it back there', () => {
    const m = mountShell(views(), {});
    m0 = (r) => m.frame(r)!;
    m.shell.show('files');
    flush();
    closeOf('files', 'Files').click();
    flush();
    expect(m.shell.layout.value.hidden).toEqual(['files']);
    expect(findView(m.shell.layout.value, 'files')!.group.id).toBe('left');
    m.railButton('Home')!.dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true }));
    flush();
    menuItem('Put back Files')!.click();
    flush();
    expect(m.shell.layout.value.hidden).toEqual([]);
    expect(findView(m.shell.layout.value, 'files')!.group).toMatchObject({ id: 'left', active: 'files' });
    expect(m.frame('files')).not.toBeNull();
    m.dispose();
  });

  it('⋯ lists every hidden view under “Put back ›”, each “Put back <title>”; a group of only hidden views draws nothing', () => {
    const m = mountShell(views(), {});
    m0 = (r) => m.frame(r)!;
    m.shell.show('outline');
    m.shell.close('layers');
    flush();
    closeOf('outline', 'Outline').click();
    flush();
    expect(m.frame('files')).not.toBeNull();
    m.frame('files')!.querySelector<HTMLElement>('[aria-label="Files: layout"]')!.click();
    flush();
    // a hidden view of another group too (Layers, the rail's): every frame reaches every hidden view
    expect(putBackRows()).toEqual(['Put back Layers', 'Put back Outline']);
    exactItem('Put back Outline')!.click();
    flush();
    expect(findView(m.shell.layout.value, 'outline')!.group).toMatchObject({ id: 'left', active: 'outline' });
    expect(m.frame('outline')).not.toBeNull();
    // every view of the group hidden: it draws nothing, its place kept
    closeOf('outline', 'Outline').click();
    flush();
    closeOf('files', 'Files').click();
    flush();
    expect(m.groupNode('left')!.getAttribute('data-shown')).toBe('false');
    expect(findView(m.shell.layout.value, 'files')!.group.id).toBe('left');
    m.dispose();
  });
});

describe('ShellView: Put back is in reach in every layout (shell §3.1)', () => {
  // The visible controls a pointer starts from: a frame's ⋯, the rail's foot, the main area's corner.
  const controls = (m: ReturnType<typeof mountShell>) =>
    m
      .qa('[aria-label$=": layout"], [aria-label="Put back"]')
      .filter(
        (el) => !el.closest('[role="menu"]') && !el.closest('[hidden], [data-shown="false"], [data-folded="true"]'),
      );
  /** Every hidden view's Put back row, from a control: the rows reachable, the control's menu left open. */
  const reach = (m: ReturnType<typeof mountShell>, control: HTMLElement) => {
    document.querySelectorAll('[role="menu"]').forEach((el) => el.remove());
    control.click();
    flush();
    return putBackRows();
  };
  const walk = (m: ReturnType<typeof mountShell>, titles: string[]) => {
    const cs = controls(m);
    expect(cs.length).toBeGreaterThan(0);
    for (const c of cs) expect(reach(m, c).sort()).toEqual(titles.map((t) => `Put back ${t}`).sort());
    // pressed, the row puts its view back
    reach(m, cs[0]);
    exactItem(`Put back ${titles[0]}`)!.click();
    flush();
    expect(m.shell.layout.value.hidden).not.toContain(titles[0].toLowerCase());
  };

  it('no rail column: every view hidden, the main area’s corner', () => {
    const m = mountShell([
      probeView('files', { home: 'left', order: 0 }),
      probeView('outline', { home: 'left', order: 1 }),
    ]);
    m.shell.show('files');
    m.shell.show('outline');
    flush();
    expect(m.rail()).toBeNull();
    m.shell.close('files', { by: 'person' });
    m.shell.close('outline', { by: 'person' });
    flush();
    walk(m, ['Files', 'Outline']);
    m.dispose();
  });

  it('every view of the rail’s group hidden: the rail’s foot', () => {
    const m = mountShell([probeView('home', { place: 'head', order: 0 }), probeView('layers', { order: 1 })]);
    m.shell.close('home', { by: 'person' });
    m.shell.close('layers', { by: 'person' });
    flush();
    walk(m, ['Home', 'Layers']);
    m.dispose();
  });

  it('only the content left: every docked view hidden', () => {
    const m = mountShell([
      probeView('home', { place: 'head', order: 0 }),
      probeView('layers', { order: 1 }),
      probeView('files', { home: 'left', order: 0 }),
      probeView('log', { home: 'bottom', order: 0 }),
    ]);
    for (const id of ['files', 'log']) m.shell.show(id);
    flush();
    for (const id of ['home', 'layers', 'files', 'log']) m.shell.close(id, { by: 'person' });
    flush();
    // no frame shows (no ⋯ in reach)
    expect(controls(m).filter((c) => c.getAttribute('aria-label') !== 'Put back')).toEqual([]);
    walk(m, ['Home', 'Layers', 'Files', 'Log']);
    m.dispose();
  });

  it('a frame shows: its ⋯ lists every hidden view, its own group’s and others’', () => {
    const m = mountShell([
      probeView('home', { place: 'head', order: 0 }),
      probeView('layers', { order: 1 }),
      probeView('files', { home: 'left', order: 0 }),
    ]);
    m.shell.show('files');
    m.shell.close('layers', { by: 'person' });
    flush();
    const more = m.frame('files')!.querySelector<HTMLElement>('[aria-label="Files: layout"]')!;
    expect(reach(m, more)).toEqual(['Put back Layers']);
    m.dispose();
  });

  it('the Put back button only while no frame shows: a hidden view beside a showing frame has none', () => {
    const putBackButton = (m: ReturnType<typeof mountShell>) =>
      m.qa('[aria-label="Put back"]').filter((el) => !el.closest('[role="menu"]'));
    const m = mountShell([
      probeView('home', { place: 'head', order: 0 }),
      probeView('layers', { order: 1 }),
      probeView('files', { home: 'left', order: 0 }),
    ]);
    m.shell.show('files');
    m.shell.close('layers', { by: 'person' });
    flush();
    // Layers is hidden, Files' frame shows (its ⋯ has Put back ›): no button in the rail's foot
    expect(m.frame('files')).not.toBeNull();
    expect(putBackButton(m)).toEqual([]);
    // every frame gone: the button, and its row returns the view
    m.shell.close('files', { by: 'person' });
    m.shell.close('home', { by: 'person' });
    flush();
    expect(m.groupNode('left')!.getAttribute('data-shown')).toBe('false');
    expect(putBackButton(m)).toHaveLength(1);
    putBackButton(m)[0].click();
    flush();
    exactItem('Put back Layers')!.click();
    flush();
    expect(m.shell.layout.value.hidden).not.toContain('layers');
    // Layers' frame shows again (Home and Files stay hidden, reached from its ⋯)
    expect(m.frame('layers')).not.toBeNull();
    expect(putBackButton(m)).toEqual([]);
    m.dispose();
  });
});

describe('ShellView: badges (shell §2)', () => {
  it('on a rail button, a tab and an edge button, a number read with the title; none for 0', () => {
    const count = new State<number | string | undefined>(3);
    const mark = new State<number | string | undefined>('new');
    const m = mountShell(
      [
        probeView('home', { place: 'head', order: 0 }),
        probeView('issues', { order: 1, badge: count }),
        probeView('files', { home: 'left', order: 0, badge: mark }),
        probeView('outline', { home: 'left', order: 1, badge: count }),
      ],
      {},
      { viewMenu: false },
    );
    // the rail's button
    const rail = m.q('nav button[aria-label="Issues, 3"]')!;
    expect(rail.querySelector('[data-badge]')!.textContent).toBe('3');
    expect(rail.getAttribute('data-tip')).toBe('Issues');
    // a tab (the left group of two views: tabs)
    m.shell.show('files');
    flush();
    const tabs = m.qa('[data-group="left"] [role="tab"]');
    expect(tabs.map((t) => t.getAttribute('aria-label'))).toEqual(['Files', 'Outline, 3']);
    expect(tabs[0].querySelector('[data-badge]')!.textContent).toBe('new');
    expect(tabs[1].querySelector('[data-badge]')!.textContent).toBe('3');
    // an edge button
    m.shell.fold('left');
    flush();
    const edge = m.qa('[data-edge="left"] [data-edge-button]');
    expect(edge.map((b) => b.getAttribute('aria-label'))).toEqual(['Files', 'Outline, 3']);
    expect(edge[0].querySelector('[data-badge]')!.textContent).toBe('new');
    // 0: no badge, the title alone
    count.set(0);
    flush();
    expect(m.q('nav button[aria-label="Issues"]')!.querySelector('[data-badge]')).toBeNull();
    expect(m.qa('[data-edge="left"] [data-edge-button]')[1].getAttribute('aria-label')).toBe('Outline');
    m.dispose();
  });
});

describe('ShellView: views registered after mount (shell §2, late views)', () => {
  const views = () => [
    probeView('home', { place: 'head', order: 0 }),
    probeView('layers', { order: 2 }),
    probeView('files', { home: 'left', order: 0 }),
  ];

  it('each at its home by order; the group’s active view stays, a folded column stays folded and its edge gains the button', () => {
    const m = mountShell(views(), {}, { viewMenu: false });
    m.shell.show('home');
    m.shell.show('files');
    m.shell.fold('left');
    flush();
    m.shell.registerViews([probeView('late', { order: 1 }).def, probeView('outline', { home: 'left', order: 1 }).def]);
    flush();
    const l = m.shell.layout.value;
    expect(railGroup(l)!.views).toEqual(['home', 'late', 'layers']);
    expect(railGroup(l)!.active).toBe('home');
    expect(m.frame('home')).not.toBeNull();
    expect(m.railButton('Late')).not.toBeNull();
    expect(findView(l, 'outline')!.group).toMatchObject({ id: 'left', views: ['files', 'outline'], active: 'files' });
    expect(findView(l, 'outline')!.group.fold).toEqual({ by: 'person' });
    expect(m.qa('[data-edge="left"] [data-edge-button]').map((b) => b.getAttribute('aria-label'))).toEqual([
      'Files',
      'Outline',
    ]);
    m.dispose();
  });

  it('a home that is not there is made at its side (not the right), open, the late view active in it; the right column folded gains a rail button', () => {
    const m = mountShell(views(), {}, { viewMenu: false });
    m.shell.show('layers');
    m.shell.fold('right');
    flush();
    m.shell.registerViews([probeView('output', { home: 'bottom' }).def, probeView('inspect', { order: 3 }).def]);
    flush();
    const l = m.shell.layout.value;
    const bottom = findView(l, 'output')!.group;
    expect(bottom.id).toBe('bottom');
    expect(bottom.active).toBe('output');
    expect(railGroup(l)!.views).not.toContain('output');
    // the default layout folds nothing at the bottom: it shows at once, no button for it
    expect(bottom.fold).toBeUndefined();
    expect(m.q('nav [data-bottom-fold]')).toBeNull();
    expect(m.frame('output')).not.toBeNull();
    expect(railGroup(l)!.fold).toEqual({ by: 'person' });
    expect(m.railButton('Inspect')).not.toBeNull();
    m.dispose();
  });
});

describe('ShellView: the bottom group folds to one button (shell §3.3)', () => {
  const views = () => [
    probeView('home', { place: 'head', order: 0 }),
    probeView('output', { home: 'bottom', order: 0, badge: new State<number | string | undefined>(3) }),
    probeView('notes', { home: 'bottom', order: 1, badge: new State<number | string | undefined>('!') }),
  ];

  it('in the rail’s foot (the default): the sum of its badges, its views’ titles; a press unfolds on the view shown last', () => {
    const m = mountShell(views(), {}, { viewMenu: false });
    m.shell.show('notes');
    flush();
    expect(m.q('[data-bottom-fold]')).toBeNull();
    m.shell.fold('bottom');
    flush();
    expect(m.groupNode('bottom')!.getAttribute('data-shown')).toBe('false');
    const button = m.q('nav [data-rail-section="bottom"] [data-bottom-fold]')!;
    // a mark counts 1: 3 + 1
    expect(button.getAttribute('aria-label')).toBe('Output · Notes, 4');
    expect(button.getAttribute('data-tip')).toBe('Output · Notes, 4');
    expect(button.querySelector('[data-badge]')!.textContent).toBe('4');
    expect(m.q('[data-bottom-handle]')).toBeNull();
    button.click();
    flush();
    expect(m.q('[data-bottom-fold]')).toBeNull();
    expect(m.groupNode('bottom')!.getAttribute('data-shown')).not.toBe('false');
    expect(m.frame('notes')).not.toBeNull();
    m.dispose();
  });

  it('as a handle at the main area’s bottom edge (`bottomFold: handle`, or with no rail)', () => {
    const m = mountShell(views(), { bottomFold: 'handle' }, { viewMenu: false });
    m.shell.show('output');
    m.shell.fold('bottom');
    flush();
    expect(m.q('nav [data-bottom-fold]')).toBeNull();
    const handle = m.q('[data-bottom-handle]')!;
    expect(m.main().contains(handle)).toBe(true);
    handle.querySelector<HTMLElement>('[data-bottom-fold]')!.click();
    flush();
    expect(m.q('[data-bottom-handle]')).toBeNull();
    expect(m.frame('output')).not.toBeNull();
    m.dispose();
    // no rail: the handle, whatever the option
    const n = mountShell(views().slice(1), {}, { viewMenu: false });
    n.shell.fold('bottom');
    flush();
    expect(n.rail()).toBeNull();
    expect(n.q('[data-bottom-handle] [data-bottom-fold]')).not.toBeNull();
    n.dispose();
  });

  it('a view registered late at the folded bottom joins it folded: the active view stays, its badge is on the fold button', () => {
    const m = mountShell(views().slice(0, 2), {}, { viewMenu: false });
    m.shell.show('output');
    m.shell.fold('bottom');
    flush();
    m.shell.registerViews([
      probeView('late', { home: 'bottom', order: 1, badge: new State<number | string | undefined>(1) }).def,
    ]);
    flush();
    const group = findView(m.shell.layout.value, 'late')!.group;
    expect(group).toMatchObject({ id: 'bottom', views: ['output', 'late'], active: 'output' });
    expect(group.fold).toEqual({ by: 'person' });
    expect(m.groupNode('bottom')!.getAttribute('data-shown')).toBe('false');
    const button = m.q('nav [data-rail-section="bottom"] [data-bottom-fold]')!;
    expect(button.getAttribute('aria-label')).toBe('Output · Late, 4');
    expect(button.querySelector('[data-badge]')!.textContent).toBe('4');
  });
});

describe('ShellView: a view moved into a folded group after a restore', () => {
  it('shows its body: a frame left in the paused group does not lose it to the pane that took it meanwhile', () => {
    const m = mountShell([
      probeView('notes', { order: 0 }),
      probeView('outline', { order: 1 }),
      probeView('files', { order: 2 }),
    ]);
    const { shell } = m;
    shell.show('notes');
    flush();
    const base = shell.save();
    // `notes` beside the content, the rail's group folded: one write, so the group's frame for `notes` is paused
    shell.split('notes', 'right', 'content', 180);
    shell.fold(railGroup(shell.layout.value)!.id);
    const side = shell.save();
    shell.restore(base);
    flush();
    expect(m.frame('notes')!.querySelector('[data-probe="notes"]')).not.toBeNull();
    shell.restore(side);
    flush();
    expect(m.frame('notes')!.querySelector('[data-probe="notes"]')).not.toBeNull();
    expect(railGroup(shell.layout.value)!.fold?.by).toBe('person');
    shell.move('notes', { kind: 'tab', group: railGroup(shell.layout.value)!.id, index: 0 });
    flush();
    expect(railGroup(shell.layout.value)!.fold).toBeUndefined();
    expect(m.frame('notes')).not.toBeNull();
    expect(m.frame('notes')!.querySelector('[data-probe="notes"]')).not.toBeNull();
    expect(m.probes.notes.scope!.active).toBe(true);
    m.dispose();
  });
});

describe('ShellView: a view’s footer', () => {
  it('moves under the body’s scroll, wherever the view writes it', async () => {
    const { ViewFooter, ViewStack } = await import('../../components/view/blocks.js');
    const { domView } = await import('../../dom/index.js');
    const m = mountShell([
      probeView('form', {
        render: domView(() => (
          <ViewStack>
            <p>content</p>
            <ViewFooter>
              <button type="button">Apply</button>
            </ViewFooter>
          </ViewStack>
        )),
      }),
    ]);
    m.shell.show('form');
    flush();
    await microtasks();
    const slot = m.frame('form')!.querySelector('[data-view-footer]')!;
    expect(slot.textContent).toBe('Apply');
    expect(m.frame('form')!.querySelector('[data-view-body] > :first-child')?.contains(slot)).toBe(false);
    m.dispose();
  });
});

describe('ShellView: tooltips', () => {
  it('installs one tooltip layer; its groups and windows are the edges a row’s card goes outside of', () => {
    const m = mountShell([probeView('home'), probeView('layers')]);
    m.shell.show('home');
    m.shell.float('layers');
    flush();
    expect(m.qa('[role="tooltip"]').length).toBe(1);
    expect(m.q('[data-group="right"]')?.hasAttribute('data-tip-edge')).toBe(true);
    expect(m.q('[data-window]')?.hasAttribute('data-tip-edge')).toBe(true);
    m.dispose();
  });

  it('none of its own with `tooltips: false`', () => {
    const m = mountShell([probeView('home')], {}, { tooltips: false });
    expect(m.q('[role="tooltip"]')).toBeNull();
    m.dispose();
  });
});

describe('ShellView: a resize bar’s double-click fits its pane (shell §3.3)', () => {
  it('the side panel takes the size its content needs; a view that fits itself (a band) does its own', () => {
    const m = mountShell([probeView('home', { place: 'head', order: 0 }), probeView('layers', { order: 1 })]);
    m.railButton('Home')?.click();
    flush();
    const group = railGroup(m.shell.layout.value)!;
    const node = m.groupNode(group.id)!;
    const bar = node.querySelector<HTMLElement>(':scope > [role="separator"]')!;
    expect(bar).toBeTruthy();
    // a label cut by 260 px at the pane's least width (jsdom lays nothing out: the boxes stubbed)
    const label = document.createElement('span');
    m.frame('home')!.append(label);
    Object.defineProperty(label, 'scrollWidth', { get: () => 360 });
    Object.defineProperty(label, 'clientWidth', { get: () => 100 });
    const rect = vi.spyOn(node, 'getBoundingClientRect').mockReturnValue({ width: 300, height: 600 } as DOMRect);
    try {
      bar.dispatchEvent(new MouseEvent('dblclick', { bubbles: true }));
      flush();
      expect(railGroup(m.shell.layout.value)!.size).toBe(180 + 260);
      // never narrower than a column's default: a label cut by less gives the default (340)

      // its size put back for the read, then the layout's
      expect(node.style.getPropertyValue('--msui-shell-size')).toBe('440px');
      // a view that fits itself (a band following its content): its own fit, not the measure
      const fitted: string[] = [];
      const off = m.shell.setFitter('home', () => {
        fitted.push('home');
        m.shell.resize(group.id, 222);
        return true;
      });
      bar.dispatchEvent(new MouseEvent('dblclick', { bubbles: true }));
      flush();
      expect(fitted).toEqual(['home']);
      expect(railGroup(m.shell.layout.value)!.size).toBe(222);
      off();
    } finally {
      rect.mockRestore();
      m.dispose();
    }
  });
});
