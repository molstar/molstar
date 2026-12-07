/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import axe from 'axe-core';
import { keyShortcutOf } from '../commands/keys.js';

// axe for the views' tests: WCAG 2.2 A and AA and best practices, less what jsdom cannot evaluate (no layout, no painted
// colors) and the page-level rules (a view is mounted in a bare container); plus a name holds the visible words (styles
// §10; WCAG 2.5.3, label in name). axe runs it under `wcag21a`; it is also enabled by id, a guard against a change of
// its tags. The gap was jsdom's: the rule reads text through a canvas jsdom lacks, it threw, and axe files a throw as
// incomplete, so it reported nothing. `giveTextCanvas` gives it one, and a check that throws is reported. jsdom lays out
// nothing, so an `overflow: hidden` ancestor (the shell's root) has no size and axe read every word in it as clipped,
// none visible: the rule checked nothing there. `withoutLayoutClips` keeps jsdom's missing layout out of the run. Its
// canary: `_test/axe-canary.test.tsx` (dom § Tests), violations planted inside the real shell.

const Tags = ['wcag2a', 'wcag2aa', 'wcag21a', 'wcag21aa', 'wcag22aa', 'best-practice'];
const Off = ['color-contrast', 'region', 'target-size'];
/** Run wherever the helper runs, never turned off by a caller: an exception is the spec's (styles §10), not a test's. */
const On = ['label-content-name-mismatch'];

/**
 * The violations under `root`, one per line with its nodes; '' when there are none. `off`: rules a caller's mount cannot
 * meet (a page-level rule in a bare container); never one of `On`.
 */
export async function axeViolations(root: Element, off: readonly string[] = []): Promise<string> {
  const kept = off.filter((id) => On.includes(id));
  if (kept.length) throw new Error(`axeViolations: ${kept.join(', ')} is never turned off (styles §10)`);
  const rules: Record<string, { enabled: boolean }> = {};
  for (const id of [...Off, ...off]) rules[id] = { enabled: false };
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
 * when it settles; outside jsdom, `run` as it is. Why: axe reads an `overflow: hidden` ancestor's box to tell what it
 * clips (a word outside it is not visible), and jsdom gives every box no size, so every word under such an ancestor read
 * as clipped and the visible words were none. Axe reads `overflow` this way only to find those clipping ancestors (a
 * scroll region reads the document's styles), so no other rule's reading changes; no clip is known without layout.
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

/**
 * An element's accessible name as axe computes it (accname: `aria-labelledby`, hidden parts it names, `aria-label`, its
 * text): what a reader announces, for a test reading a name against the words shown.
 */
export function accessibleName(el: Element): string {
  const root = el.ownerDocument.documentElement;
  axe.setup(root);
  try {
    return axe.commons.text.accessibleText(el).trim();
  } finally {
    axe.teardown();
  }
}
