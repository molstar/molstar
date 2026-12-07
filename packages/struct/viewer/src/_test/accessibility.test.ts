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

// A copy of `@molstar/ui`'s views' axe helper (`axeViolations`, `packages/ui/src/testing/axe.ts`; its `testing/` is not
// published): keep the two the same; its canary is below ('the canary: …'). A name holds the visible words (ui's styles
// §10; WCAG 2.5.3, label in name): `label-content-name-mismatch` enabled by id, a toggle's incomplete mismatch and a
// check that threw reported, the one listed exception (a control showing only the chord it lists in
// `aria-keyshortcuts`), axe's text canvas in jsdom, no `overflow: hidden` clip read from jsdom's sizeless boxes (the
// shell's root is one: every word in it read as clipped).
const Tags = ['wcag2a', 'wcag2aa', 'wcag21a', 'wcag21aa', 'wcag22aa', 'best-practice'];
const On = ['label-content-name-mismatch'];

async function violations(root: Element): Promise<string> {
  const rules: Record<string, { enabled: boolean }> = {};
  for (const id of Off) rules[id] = { enabled: false };
  for (const id of On) rules[id] = { enabled: true };
  giveTextCanvas();
  const r = await withoutLayoutClips(() =>
    axe.run(root, {
      runOnly: { type: 'tag', values: Tags },
      rules,
      resultTypes: ['violations', 'incomplete'],
      elementRef: true,
    }),
  );
  const nodes = (results: axe.Result[], keep: (v: axe.Result, n: axe.NodeResult) => boolean, help = (h: string) => h) =>
    results
      .map((v) => ({ ...v, help: help(v.help), nodes: v.nodes.filter((n) => keep(v, n)) }))
      .filter((v) => v.nodes.length);
  const named = (v: axe.Result, n: axe.NodeResult) => v.id !== On[0] || !showsItsShortcut(n.element);
  const violations = nodes(r.violations, named);
  // axe leaves a toggle's mismatch (a checkbox, a switch, a menu checkbox: `valueTextRoles`) incomplete, its words
  // perhaps its value; a toggle here says its state by `aria-checked`, so the words it shows are its name's
  const toggles = nodes(r.incomplete, (v, n) => v.id === On[0] && checks(n).some(isValueText) && named(v, n));
  // a rule whose check threw is "incomplete", not a violation: reported, or it would pass unchecked
  const failed = nodes(
    r.incomplete,
    (_, n) => checks(n).some((c) => c.id === 'error-occurred'),
    (h) => `axe failed to check it: ${h}`,
  );
  return [...violations, ...toggles, ...failed]
    .map((v) => `${v.id}: ${v.help}\n${v.nodes.map((n) => `  ${n.html}`).join('\n')}`)
    .join('\n');
}

const checks = (n: axe.NodeResult) => [...n.none, ...n.all, ...n.any];
const isValueText = (c: axe.CheckResult) => (c.data as { messageKey?: string } | null)?.messageKey === 'valueText';

/**
 * The listed exception to a name holding the visible words (styles §10): a control that shows only a chord with a
 * modifier (`⌘K`, `Ctrl+Shift+Z`: `keyShortcutOf`'s) it lists in `aria-keyshortcuts`, its modifiers in any order. A
 * key alone (`?`, `F1`) is words, as a caption's name reads it: never exempt. Why: a chord is pressed, not read; its
 * shortcut says it, out of the name.
 */
function showsItsShortcut(el: Element | undefined): boolean {
  const shown = el ? keyShortcutOf(el.textContent ?? '') : undefined;
  if (!shown) return false;
  const chord = (keys: string) => {
    const parts = keys.endsWith('++') ? [...keys.slice(0, -2).split('+'), 'Plus'] : keys.split('+');
    const key = parts.pop()!.toLowerCase();
    return `${parts
      .map((p) => p.toLowerCase())
      .sort()
      .join('+')}|${key}`;
  };
  const want = chord(shown);
  return (el?.getAttribute('aria-keyshortcuts') ?? '').split(/\s+/).some((k) => k && chord(k) === want);
}

/**
 * Gives axe, for its next run, a 2D canvas context where the document has none (jsdom), in axe's own cache (the key it
 * reads; a run clears its cache when it ends), so no view's canvas asked for during the run sees it. Why: axe reads the
 * visible words of a name through a canvas (`label-content-name-mismatch` drops an icon font's ligature, e.g. "close"
 * drawn as ✕), and throws without one. This context draws every character as ink of the same width, so no text reads
 * as a ligature: the visible words are the text, as an icon that is no text (an SVG) is none.
 */
function giveTextCanvas(): void {
  if (!globalThis.navigator?.userAgent.includes('jsdom')) return;
  const canvas = { width: 0, height: 0 };
  const context = {
    canvas,
    measureText: (text: string) => ({ width: 10 * [...text].length }),
    fillText() {},
    clearRect() {},
    getImageData: (_x: number, _y: number, w: number, h: number) => ({
      data: new Uint8ClampedArray(Math.max(1, Math.ceil(w)) * Math.max(1, Math.ceil(h)) * 4).fill(255),
    }),
  };
  (axe as unknown as { _cache: { set(key: string, value: unknown): void } })._cache.set('canvasContext', context);
}

type StyleReader = (this: { actualNode?: Node }, property: string) => string;
const virtualNode = (axe as unknown as { VirtualNode: { prototype: { getComputedStylePropertyValue: StyleReader } } })
  .VirtualNode.prototype;

/**
 * Runs `run` with axe reading no element's `overflow` as `hidden` where the document lays out nothing (jsdom), restored
 * when it settles. Why: axe reads an `overflow: hidden` ancestor's box to tell what it clips, and jsdom gives every box
 * no size, so every word under one read as clipped and the visible words were none. Axe reads `overflow` this way only
 * to find those clipping ancestors, so no other rule's reading changes; no clip is known without layout.
 */
async function withoutLayoutClips<T>(run: () => Promise<T>): Promise<T> {
  if (!globalThis.navigator?.userAgent.includes('jsdom')) return run();
  const read = virtualNode.getComputedStylePropertyValue;
  virtualNode.getComputedStylePropertyValue = function (property) {
    const value = read.call(this, property);
    return property === 'overflow' && value === 'hidden' ? 'visible' : value;
  };
  try {
    return await run();
  } finally {
    virtualNode.getComputedStylePropertyValue = read;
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

  it('a name without the words its control shows is reported (WCAG 2.5.3), a toggle too, never a chord caption its shortcut', async () => {
    const probe = document.createElement('div');
    probe.innerHTML =
      '<button type="button" aria-label="Speed">2×</button>' +
      '<button type="button" aria-label="Search" aria-keyshortcuts="Shift+Control+Z">Ctrl+Shift+Z</button>' +
      '<div role="menu"><div role="menuitemcheckbox" aria-checked="true" tabindex="-1" aria-label="Show annotations">Labels</div></div>';
    viewer.root.append(probe);
    try {
      expect(await violations(probe)).toBe(
        'label-content-name-mismatch: Elements must have their visible text as part of their accessible name\n' +
          '  <button type="button" aria-label="Speed">2×</button>\n' +
          'label-content-name-mismatch: Elements must have their visible text as part of their accessible name\n' +
          '  <div role="menuitemcheckbox" aria-checked="true" tabindex="-1" aria-label="Show annotations">Labels</div>',
      );
    } finally {
      probe.remove();
    }
  });

  // The canary of the copy above (ui's dom § Tests: canaries): planted inside an open view, under the shell root's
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
      const report = await violations(viewer.root);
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
