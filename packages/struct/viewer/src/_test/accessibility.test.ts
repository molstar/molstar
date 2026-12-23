// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { isMac } from '@molstar/ui/keys/keys';
import { flush } from '@molstar/ui/dom';
import { flushAnnouncements } from '@molstar/ui/dom/announce';
import { announcerRegion } from '@molstar/ui/testing/announcer';
import { axeViolations } from '@molstar/ui/testing/axe';
import type { StructPlugin } from '@molstar/struct-plugin';
import type { StructViewer } from '../index.js';
import { defaultPlugin, key, load1cbs, mountViewer } from './fixture.js';

// The shell's accessibility (viewer › Hosts › Accessibility): axe over the viewer's main states in jsdom (WCAG 2.2 A
// and AA and best practices, less what jsdom cannot evaluate and the page-level rules: the viewer is mounted in a bare
// container), the landmarks, the canvas's label and its keyboard path, the live status.

let plugin: StructPlugin;
let viewer: StructViewer;
let close: () => Promise<void>;
beforeAll(async () => {
  plugin = await defaultPlugin();
  ({ viewer, close } = await mountViewer(plugin));
});
afterAll(async () => {
  await close();
  await plugin.dispose();
});

const open = async (view: string) => {
  expect((await viewer.run('view.open', { view })).ok).toBe(true);
  await viewer.settle();
  flush();
};

describe('the shell, by axe', () => {
  it('Home at start, empty', async () => {
    expect(await axeViolations(viewer.root)).toBe('');
  });

  it('Scene with a structure, then Settings, History, Help', async () => {
    await load1cbs(plugin);
    for (const view of ['scene', 'settings', 'history', 'help']) {
      await open(view);
      expect(`${view}: ${await axeViolations(viewer.root)}`).toBe(`${view}: `);
    }
  });

  it('a name without the words its control shows is reported (WCAG 2.5.3), a toggle and a key shown as words too', async () => {
    const probe = document.createElement('div');
    probe.innerHTML =
      '<button type="button" aria-label="Speed">2×</button>' +
      '<button type="button" aria-label="Search" aria-keyshortcuts="Shift+Control+Z">Ctrl+Shift+Z</button>' +
      '<div role="menu"><div role="menuitemcheckbox" aria-checked="true" tabindex="-1" aria-label="Show annotations">Labels</div></div>';
    viewer.root.append(probe);
    try {
      expect(await axeViolations(probe)).toBe(
        'label-content-name-mismatch: Elements must have their visible text as part of their accessible name\n' +
          '  <button type="button" aria-label="Speed">2×</button>\n' +
          '  <button type="button" aria-label="Search" aria-keyshortcuts="Shift+Control+Z">Ctrl+Shift+Z</button>\n' +
          'label-content-name-mismatch: Elements must have their visible text as part of their accessible name\n' +
          '  <div role="menuitemcheckbox" aria-checked="true" tabindex="-1" aria-label="Show annotations">Labels</div>',
      );
    } finally {
      probe.remove();
    }
  });

  // The canary of ui's axe helper in this composition (ui's dom § Tests: canaries): planted inside an open view, under the shell root's
  // `overflow: hidden` (jsdom's sizeless box) and under one of their own, a name without its visible words and an
  // unnamed button are reported by a run over the whole viewer. Why: a check that reports nothing passes every state;
  // this fails then. Medium (a run over the whole viewer, a second or more): ui's own canary is the quick one.
  it('the canary: violations planted in an open view, under the clipping root, are reported', {
    tags: ['medium'],
  }, async () => {
    await open('settings');
    const frame = viewer.root.querySelector('[data-msui-view]');
    expect(frame).not.toBeNull();
    const planted = document.createElement('div');
    planted.style.overflow = 'hidden';
    planted.innerHTML =
      '<button type="button" aria-label="Speed" data-mismatch="">2×</button><button type="button" data-unnamed=""></button>';
    frame!.append(planted);
    try {
      const clipping: Element[] = [];
      for (let el = planted.parentElement; el && el !== viewer.root; el = el.parentElement)
        if (getComputedStyle(el).overflow === 'hidden') clipping.push(el);
      // the composition the check guards: the shell's own sheet clips an ancestor
      expect(clipping.length).toBeGreaterThan(0);
      const report = await axeViolations(viewer.root);
      expect(report).toMatch(
        /^label-content-name-mismatch: .*\n {2}<button [^\n]*aria-label="Speed"[^\n]*>2×<\/button>/m,
      );
      expect(report).toMatch(/^button-name: .*\n {2}<button [^\n]*data-unnamed=""[^\n]*><\/button>/m);
      expect(report.split('\n').filter((l) => !l.startsWith('  '))).toHaveLength(2);
    } finally {
      planted.remove();
    }
  });

  it('the command menu open', async () => {
    expect((await viewer.run('view.open-commands', {})).ok).toBe(true);
    flush();
    expect(await axeViolations(viewer.root)).toBe('');
    viewer.menu.close();
    flush();
  });
});

describe('landmarks, the canvas, the status', () => {
  it('the main area a named region, the rail a nav of named tab lists, the status said by the announcer', () => {
    const root = viewer.root;
    // a viewer sits in a page that has its own `main`: its main area is a named region, its rail a nav
    expect(root.querySelector('[role="region"][aria-label="Main area"]')).not.toBeNull();
    expect(
      root.querySelector('nav[aria-label]')?.querySelectorAll('[role="tablist"][aria-label] [role="tab"]').length,
    ).toBeGreaterThan(3);
    // the status's words go to the document's one announcer (ui's dom §7), never a region of the viewer's own
    expect(root.querySelector('[aria-live="polite"]')).toBeNull();
    viewer.status.post('Saved the session');
    flush();
    flushAnnouncements();
    expect(announcerRegion()?.lastElementChild?.textContent).toBe('Saved the session');
  });

  it("the canvas: a named 3D view in the tab order (what is loaded), its keys the keymap's canvas scope", async () => {
    // 1CBS loaded here when no test before has (any order, `--sequence.shuffle`)
    if (!plugin.models.scene.roots.value.length) {
      await load1cbs(plugin);
      await viewer.settle();
      flush();
    }
    const canvas = viewer.root.querySelector<HTMLElement>('[data-msui-stage-canvas]')!;
    expect(canvas.tabIndex).toBe(0);
    expect(canvas.getAttribute('role')).toBe('group');
    expect(canvas.getAttribute('aria-roledescription')).toBe('3D view');
    expect(canvas.getAttribute('aria-label')).toBe('1CBS');
    expect(canvas.getAttribute('aria-keyshortcuts')?.split(' ')).toEqual(expect.arrayContaining(['R', 'F', 'B']));
    // the keyboard path: the focus on the canvas, mod+A selects everything as a canvas key (R and F need a drawn view)
    const runs: string[] = [];
    const sub = plugin.events.command.subscribe((e) => runs.push(e.id));
    const modA = isMac() ? { metaKey: true } : { ctrlKey: true };
    // outside the canvas's scope the key is none of the viewer's
    key(viewer.root, 'a', modA);
    await viewer.settle();
    expect(runs).toEqual([]);
    canvas.focus();
    key(canvas, 'a', modA);
    await viewer.settle();
    sub.unsubscribe();
    expect(runs).toContain('selection.all');
    await plugin.commands.run('session.clear', { confirm: true });
    await viewer.settle();
    expect(canvas.getAttribute('aria-label')).toBe('Nothing loaded');
  });
});
