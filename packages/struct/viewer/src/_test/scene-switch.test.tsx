// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The switch of Scene's other rows (viewer › Scene › Other rows, The switch): a lazy part's row, off, turned on by one
// press through its code, what it runs first (held here: a slow network, a slow machine) and its edit; turned back on
// its way; refused; one row with the node it made.

import { State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { flush } from '@molstar/ui/dom';
import type { StructCommand, StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { until as waitUntil } from '@molstar/test-harness/wait';
import { afterEach, describe, expect, it } from 'vitest';
import { DefaultStructViewerSpec, type LazyStructViewerExtension } from '../index.js';
import { load1cbs, microtasks, mountViewer } from './fixture.js';

let plugin: StructPlugin | undefined;
let m: Awaited<ReturnType<typeof mountViewer>> | undefined;
afterEach(async () => {
  await m?.close();
  await plugin?.dispose();
  m = plugin = undefined;
});

/** A lazy extension with a slow row: `slow.make` (held) then `slow.show`; what ran. */
async function open(given: { fail?: () => string | undefined } = {}) {
  const ran: string[] = [];
  const shown = new State(false);
  let release!: () => void;
  const held: { gate: Promise<void> } = { gate: Promise.resolve() };
  const hold = () => (held.gate = new Promise<void>((r) => (release = r)));
  const params = () => ({ structure: PD.Text(''), visible: PD.Boolean(true) });
  const make: StructCommand<{ structure: string }> = {
    id: 'slow.make',
    title: 'Make',
    category: 'Slow',
    effect: 'read',
    params,
    async run(_args, _run, signal) {
      ran.push('make');
      await Promise.race([
        held.gate,
        new Promise<never>((_, no) => signal.addEventListener('abort', () => no(new Error('stopped')))),
      ]);
      const why = given.fail?.();
      if (why) throw new Error(why);
      return { changed: false };
    },
  };
  const show: StructCommand<{ structure: string; visible: boolean }> = {
    id: 'slow.show',
    title: 'Show',
    category: 'Slow',
    effect: 'view',
    params,
    async run({ visible }) {
      ran.push(`show:${visible}`);
      shown.set(visible);
      return {};
    },
  };
  const eye = { command: 'slow.show', working: 'Computing…', first: { command: 'slow.make' } } as const;
  const row = { place: 'scene-other-row', id: 'slow.row', label: 'Slow', about: 'Computed here', eye } as const;
  const viewer: LazyStructViewerExtension = {
    id: 'slow',
    stub: { places: [row] },
    load: async () => ({
      id: 'slow',
      places: [{ ...row, line: () => new State('30 Å'), eye: { ...eye, shown: () => shown } }],
    }),
  };
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [
      {
        id: 'slow',
        title: 'Slow',
        stub: {
          commands: [
            { id: 'slow.make', title: 'Make', category: 'Slow', effect: 'read' },
            { id: 'slow.show', title: 'Show', category: 'Slow', effect: 'view' },
          ],
        },
        load: async () => ({ id: 'slow', title: 'Slow', commands: () => [make, show] as unknown as StructCommand[] }),
      },
    ],
  });
  await load1cbs(plugin);
  m = await mountViewer(plugin, { ...DefaultStructViewerSpec(), extensions: [viewer] });
  await m.viewer.run('view.open', { view: 'scene' });
  await settle();
  return { ran, shown, hold, release: () => release() };
}

const settle = async () => {
  await m!.viewer.settle();
  await microtasks();
  flush();
};
const until = (ok: () => boolean) =>
  waitUntil(() => {
    flush();
    expect(ok()).toBe(true);
  });
const scene = () => m!.el.querySelector('[data-msui-view="core.tab.scene"]') as HTMLElement;
const row = () =>
  scene().querySelector('[data-scene-key$="/place:slow.row"]')!.closest<HTMLElement>('[role="treeitem"]')!;
const eye = (root = row()) => root.querySelector<HTMLButtonElement>('button[aria-label="Visibility of Slow"]')!;
const press = (b: HTMLElement) => {
  b.click();
  flush();
};
const inspector = () => scene().querySelector('[data-scene-inspector]') as HTMLElement;
const state = () => plugin!.extensions.list.value.find((e) => e.id === 'slow')?.state;
const word = (name: string) =>
  [...inspector().querySelectorAll<HTMLButtonElement>('button')].find((b) => b.textContent?.trim() === name);

describe('the switch of an other row', () => {
  it('a stub is a row that is off: what it does, its eye; a pick loads nothing; one press from off to shown', async () => {
    const { ran, hold, release } = await open();
    expect(row().textContent).toContain('Computed here');
    expect(eye().getAttribute('aria-pressed')).toBe('false');
    press(row());
    await settle();
    expect(state()).toBe('stub');
    expect(inspector().textContent).toContain('Computed here.');
    expect(word('Show')).toBeTruthy();
    hold();
    press(eye());
    // the press's own flush: before the part's code, before any run
    expect(ran).toEqual([]);
    expect(eye().getAttribute('aria-pressed')).toBe('true');
    expect(row().textContent).toContain('Computing…');
    expect(inspector().textContent).toContain('Computing…');
    await until(() => ran.length === 1);
    // the loaded row took the stub's place, on with the same press
    expect(row().textContent).toContain('Computing…');
    release();
    await settle();
    expect(ran).toEqual(['make', 'show:true']);
    expect(eye().getAttribute('aria-pressed')).toBe('true');
    expect(row().textContent).toContain('30 Å');
    expect(word('Show')).toBeUndefined();
  });

  it('pressed again on its way it turns back: the work stopped, nothing shown', async () => {
    const { ran, hold } = await open();
    hold();
    press(eye());
    await until(() => ran.length === 1);
    press(eye());
    expect(eye().getAttribute('aria-pressed')).toBe('false');
    await plugin!.commands.transactions.idle();
    await settle();
    expect(ran).toEqual(['make']);
    expect(eye().getAttribute('aria-pressed')).toBe('false');
    expect(row().textContent).not.toContain('Failed');
  });

  it('a failure puts it back and says why; Retry is the same press', async () => {
    let why: string | undefined = 'No answer from the server';
    const { ran } = await open({ fail: () => why });
    press(row());
    await settle();
    press(eye());
    await plugin!.commands.transactions.idle();
    await settle();
    expect(eye().getAttribute('aria-pressed')).toBe('false');
    expect(row().textContent).toContain('No answer from the server');
    expect(inspector().textContent).toContain('No answer from the server');
    why = undefined;
    press(word('Retry')!);
    expect(eye().getAttribute('aria-pressed')).toBe('true');
    await plugin!.commands.transactions.idle();
    await settle();
    expect(ran).toEqual(['make', 'make', 'show:true']);
    expect(row().textContent).toContain('30 Å');
  });
});
