// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { DefaultStatusLabels } from '@molstar/ui/status/status-line';
import type { StructPlugin } from '@molstar/struct-plugin';
import { createStructViewer, DefaultStructViewerSpec, type StructViewer } from '../index.js';
import { defaultPlugin, microtasks } from './fixture.js';

// A viewer in somebody's page (viewer › Hosts › Embedding, Home, Places): the page's focus stays its own, a part left
// out leaves no dead control, two viewers in one element are said.

let plugin: StructPlugin;
let el: HTMLElement;
let viewers: StructViewer[] = [];
beforeAll(async () => {
  plugin = await defaultPlugin();
  return () => plugin.dispose();
});
beforeEach(() => {
  document.body.innerHTML = '<input id="page"><div id="host"></div>';
  el = document.getElementById('host')!;
});
afterEach(async () => {
  for (const v of viewers) await v.dispose();
  viewers = [];
  document.body.innerHTML = '';
});
const open = async (spec = DefaultStructViewerSpec(), options = {}, over = plugin) => {
  const v = await createStructViewer(over, el, spec, options);
  viewers.push(v);
  await microtasks();
  return v;
};

describe('the focus (viewer › Home)', () => {
  it('is never taken from the page at start', async () => {
    await open();
    expect(document.activeElement).toBe(document.body);
  });

  it('a page that is the viewer’s gives it (`autofocus`), a field of the page’s excepted', async () => {
    document.getElementById('page')!.focus();
    await open({ ...DefaultStructViewerSpec(), autofocus: true });
    expect(document.activeElement?.id).toBe('page');
    await viewers.pop()!.dispose();
    (document.activeElement as HTMLElement).blur();
    await open({ ...DefaultStructViewerSpec(), autofocus: true });
    expect(document.activeElement?.matches('[data-well] input')).toBe(true);
  });
});

describe('a part left out (viewer › Places)', () => {
  const without = (...ids: string[]) => ({
    ...DefaultStructViewerSpec(),
    overrides: Object.fromEntries(ids.map((id) => [id, null])),
  });
  const failure = async (v: StructViewer) => {
    await v.run('data.load-url', { url: 'ftp://nowhere/x.cif' });
    await microtasks();
    return v.status.current.value?.actions?.map((a) => a.label) ?? [];
  };

  it('the theme’s rail item is a part: there by default, last; removed by its id', async () => {
    const v = await open();
    expect(v.shell.railItems.value.at(-1)?.id).toBe('core.rail.theme');
    await viewers.pop()!.dispose();
    const w = await open(without('core.rail.theme'));
    expect(w.shell.railItems.value.some((i) => i.id === 'core.rail.theme')).toBe(false);
  });

  it('without History a failure offers no Show, and its line opens nothing', async () => {
    const all = await open();
    expect(await failure(all)).toContain('Show');
    expect(all.root.querySelector(`[data-tip="${DefaultStatusLabels.showProblems}"]`)).not.toBeNull();
    await viewers.pop()!.dispose();
    const v = await open(without('core.tab.history'));
    expect(await failure(v)).not.toContain('Show');
    expect(v.root.querySelector(`[data-tip="${DefaultStatusLabels.showProblems}"]`)).toBeNull();
  });
});

describe('two viewers in one element (viewer › Composition)', () => {
  it('are said once both stay; one that leaves as the next comes is not', async () => {
    const other = await defaultPlugin();
    try {
      const warn = vi.spyOn(console, 'warn').mockImplementation(() => {});
      let due: (() => void)[] = [];
      const timers = {
        setTimeout: (fn: () => void, ms: number) => (ms === 1000 ? due.push(fn) : 0),
        clearTimeout: () => {},
      };
      await open();
      await open(undefined, { timers }, other);
      for (const fn of due) fn();
      expect(warn).toHaveBeenCalledTimes(1);
      expect(
        other.models.log.latest(
          'Two viewers share one element and cover each other: dispose the first, or give each its own element.',
        )?.code,
      ).toBe('struct.viewer.element-shared');
      await viewers.pop()!.dispose();
      // the first leaves meanwhile
      due = [];
      warn.mockClear();
      await open(undefined, { timers }, other);
      await viewers.shift()!.dispose();
      for (const fn of due) fn();
      expect(warn).not.toHaveBeenCalled();
    } finally {
      for (const v of viewers) await v.dispose();
      viewers = [];
      await other.dispose();
    }
  });
});
