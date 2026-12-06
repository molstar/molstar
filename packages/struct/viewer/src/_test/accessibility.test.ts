// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import axe from 'axe-core';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { isMac, keyShortcutOf } from '@molstar/ui/commands/keys';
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

// a name holds the visible words (WCAG 2.5.3, label in name), as `@molstar/ui`'s views' helper runs it: enabled by id,
// with the 2D canvas axe reads text through (jsdom has none: the check threw, filed as incomplete, reported nothing)
const On = ['label-content-name-mismatch'];

async function violations(root: Element): Promise<string> {
  const rules: axe.RuleObject = {};
  for (const id of Off) rules[id] = { enabled: false };
  for (const id of On) rules[id] = { enabled: true };
  const r = await withTextCanvas(() =>
    axe.run(root, {
      runOnly: { type: 'tag', values: ['wcag2a', 'wcag2aa', 'wcag21a', 'wcag21aa', 'wcag22aa', 'best-practice'] },
      rules,
      iframes: false,
      resultTypes: ['violations', 'incomplete'],
      elementRef: true,
    }),
  );
  // the listed exception (ui's styles §10): a control showing only the key it lists in `aria-keyshortcuts`
  const violations = r.violations
    .map((v) => (v.id === On[0] ? { ...v, nodes: v.nodes.filter((n) => !showsItsShortcut(n.element)) } : v))
    .filter((v) => v.nodes.length);
  // a check that threw is incomplete, not a violation: reported, or it would pass unchecked
  const failed = r.incomplete
    .map((v) => ({
      ...v,
      nodes: v.nodes.filter((n) => [...n.none, ...n.all, ...n.any].some((c) => c.id === 'error-occurred')),
    }))
    .filter((v) => v.nodes.length);
  return [...violations, ...failed]
    .map((v) => `${v.id}: ${v.help}\n${v.nodes.map((n) => `  ${n.html.slice(0, 160)}`).join('\n')}`)
    .join('\n');
}

function showsItsShortcut(el: Element | undefined): boolean {
  const keys = el ? keyShortcutOf(el.textContent ?? '') : undefined;
  return !!keys && !!el?.getAttribute('aria-keyshortcuts')?.split(' ').includes(keys);
}

/** A 2D context drawing every character as ink of one width, so no text reads as an icon font's ligature. */
async function withTextCanvas<T>(run: () => Promise<T>): Promise<T> {
  const proto = HTMLCanvasElement.prototype;
  const own = proto.getContext;
  proto.getContext = function (this: HTMLCanvasElement, id: string) {
    if (id !== '2d') return own.call(this, id as '2d');
    return {
      canvas: this,
      measureText: (text: string) => ({ width: 10 * [...text].length }),
      fillText() {},
      clearRect() {},
      getImageData: (_x: number, _y: number, w: number, h: number) => ({
        data: new Uint8ClampedArray(Math.max(1, Math.ceil(w)) * Math.max(1, Math.ceil(h)) * 4).fill(255),
      }),
    } as unknown as CanvasRenderingContext2D;
  } as typeof proto.getContext;
  try {
    return await run();
  } finally {
    proto.getContext = own;
  }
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

  it('a name without the words its control shows is reported (WCAG 2.5.3), a key caption its shortcut is not', async () => {
    const probe = document.createElement('div');
    probe.innerHTML =
      '<button type="button" aria-label="Speed">2×</button>' +
      '<button type="button" aria-label="Search" aria-keyshortcuts="Control+K">Ctrl+K</button>';
    viewer.root.append(probe);
    try {
      expect(await violations(probe)).toBe(
        'label-content-name-mismatch: Elements must have their visible text as part of their accessible name\n' +
          '  <button type="button" aria-label="Speed">2×</button>',
      );
    } finally {
      probe.remove();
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
