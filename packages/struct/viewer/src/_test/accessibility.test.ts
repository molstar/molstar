// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import axe from 'axe-core';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { isMac } from '@molstar/ui/commands/keys';
import { flush } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
import type { StructViewer } from '../index.js';
import { defaultPlugin, key, load1cbs, mountViewer } from './fixture.js';

// The shell's accessibility (viewer › Hosts › Accessibility): axe over the viewer's main states in jsdom (WCAG 2.2 A
// and AA and best practices, less what jsdom cannot evaluate and the page-level rules: the viewer is mounted in a bare
// container), the landmarks, the canvas's label and its keyboard path, the live status.
const Off = [
  'color-contrast',
  'color-contrast-enhanced',
  'target-size',
  'scrollable-region-focusable',
  'document-title',
  'html-has-lang',
  'html-lang-valid',
  'landmark-one-main',
  'page-has-heading-one',
  'region',
  'bypass',
];

async function violations(root: Element): Promise<string> {
  const rules: axe.RuleObject = {};
  for (const id of Off) rules[id] = { enabled: false };
  const r = await axe.run(root, {
    runOnly: { type: 'tag', values: ['wcag2a', 'wcag2aa', 'wcag21a', 'wcag21aa', 'wcag22aa', 'best-practice'] },
    rules,
    iframes: false,
    resultTypes: ['violations'],
  });
  return r.violations
    .map((v) => `${v.id}: ${v.help}\n${v.nodes.map((n) => `  ${n.html.slice(0, 160)}`).join('\n')}`)
    .join('\n');
}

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
    expect(await violations(viewer.root)).toBe('');
  });

  it('Scene with a structure, then Settings, History, Help', async () => {
    await load1cbs(plugin);
    for (const view of ['scene', 'settings', 'history', 'help']) {
      await open(view);
      expect(`${view}: ${await violations(viewer.root)}`).toBe(`${view}: `);
    }
  });

  it('the command menu open', async () => {
    expect((await viewer.run('view.open-commands', {})).ok).toBe(true);
    flush();
    expect(await violations(viewer.root)).toBe('');
    viewer.menu.close();
    flush();
  });
});

describe('landmarks, the canvas, the status', () => {
  it('the main area a named region, the rail a nav of named tab lists, a polite status', () => {
    const root = viewer.root;
    // a viewer sits in a page that has its own `main`: its main area is a named region, its rail a nav
    expect(root.querySelector('[role="region"][aria-label="Main area"]')).not.toBeNull();
    expect(
      root.querySelector('nav[aria-label]')?.querySelectorAll('[role="tablist"][aria-label] [role="tab"]').length,
    ).toBeGreaterThan(3);
    expect(root.querySelector('[role="status"][aria-live="polite"]')).not.toBeNull();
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
