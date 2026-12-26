/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { until as waitUntil } from '@molstar/test-harness/wait';
import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import { State } from '@molstar/core/reactive';
import { flush, flushFrame, render } from '@molstar/ui/dom';
import { pointer } from '@molstar/ui/testing/gestures';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { densityServerCif, recordingAssets, testStructPlugin } from '@molstar/struct-plugin/testing';
import { DensityOr } from '../views/scene/scene-density-view.js';
import { SceneTreeModel } from '../views/scene/scene-tree.js';
import { load1cbs, microtasks, mountViewer } from './fixture.js';

// A structure's Density as Scene draws it (viewer › Volume › Density), over a recorded density server (no network):
// each channel's level row under its histogram (its value in the unit, a field to type into, moving with the marker),
// the region's histogram in the well (a new region, a new one), a marker dragged live and one step at its release.

const header = JSON.stringify({
  formatVersion: '1.0.0',
  axisOrder: [0, 1, 2],
  origin: [0, 0, 0],
  dimensions: [1, 1, 1],
  spacegroup: { number: 1, size: [16, 16, 16], angles: [90, 90, 90], isPeriodic: false },
  channels: ['2FO-FC', 'FO-FC'],
  valueType: 'float32',
  blockSize: 96,
  sampling: [
    {
      byteOffset: 0,
      rate: 1,
      sampleCount: [9, 9, 9],
      valuesInfo: [
        { mean: 0, min: -1, max: 1, sigma: 0.25 },
        { mean: 0, min: -1, max: 1, sigma: 0.25 },
      ],
    },
  ],
  availablePrecisions: [{ precision: 0, maxVoxels: 1_000_000 }],
  isAvailable: true,
});
/** The regions a 9³ blob and a 5³ blob in turn: a new region draws another histogram. */
let regions = 0;
const recorded = recordingAssets((url) => {
  if (url === 'fixture:ds/x-ray/1cbs') return header;
  if (url.startsWith('fixture:ds/x-ray/1cbs/')) return densityServerCif({ n: regions++ % 2 === 0 ? 9 : 5 });
  return undefined;
});

let plugin: StructPlugin;
let m: Awaited<ReturnType<typeof mountViewer>>;
/** The channels' fields as the stream opened (each test leaves its own levels: the tests run in any order). */
let defaults: string[];
beforeAll(async () => {
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    config: { volume: { streaming: { server: 'fixture:ds' } } },
    assets: recorded,
  });
  await load1cbs(plugin);
  m = await mountViewer(plugin);
  await m.viewer.run('view.open', { view: 'scene' });
  await settle();
  // the Density row picked, streaming turned on from its inspector
  // Extras, open by default (viewer › Scene › Extras)
  await until(() => row('Extras'));
  await until(() => row('Density'));
  await click(row('Density'));
  await until(() => inspector().textContent?.includes('Streaming is off.'));
  const on = [...inspector().querySelectorAll('button')].find((b) => b.textContent?.trim() === 'Stream density')!;
  await click(on);
  await until(() => field('fo-fc(-ve)'));
  defaults = ['2fo-fc', 'fo-fc(+ve)', 'fo-fc(-ve)'].map((c) => field(c).value);
});
afterAll(async () => {
  await m?.close();
  await plugin?.dispose();
});

async function settle() {
  await (m ? m.viewer.settle() : plugin.settle());
  // turns, not a condition: this helper settles whatever the test did (no one thing to wait on); the lazy chunks are
  // preloaded by the fixture, so these only let the mount and the reads follow
  for (let i = 0; i < 4; i++) {
    await new Promise((r) => setTimeout(r, 0));
    await microtasks();
  }
}
const scene = () => m.el.querySelector('[data-msui-view="core.tab.scene"]') as HTMLElement;
const rows = () => [...scene().querySelectorAll<HTMLElement>('[role="treeitem"]')];
const row = (text: string) => rows().find((r) => (r.textContent ?? '').startsWith(text))!;
const inspector = () => scene().querySelector('[data-scene-inspector]') as HTMLElement;
async function until(found: () => unknown) {
  await waitUntil(() => !!found());
  flush();
  expect(found()).toBeTruthy();
}
const click = async (el: HTMLElement) => {
  el.click();
  flush();
  await settle();
};
const section = (title: string) => inspector().querySelector<HTMLElement>(`section[aria-label="${title}"]`)!;
const plotOf = (title: string) => section(title).children[1] as HTMLElement;
const field = (channel: string) =>
  inspector().querySelector<HTMLInputElement>(`[data-density-level="${channel}"] input`)!;
const marker = (label: string) =>
  inspector().querySelector<HTMLElement>(`[role="slider"][aria-label="${label} iso value"]`)!;
const steps = () => plugin.models.history.steps.value.length;
/** The Density row picked (its inspector: the region and every level), as the file starts. */
const pickDensity = async () => {
  await click(row('Density'));
  await until(() => field('2fo-fc') && field('fo-fc(-ve)'));
};
/** The 2Fo-Fc row picked (its inspector: its level, color, opacity, wireframe). */
const pickChannel = async () => {
  if (!row('2Fo-Fc')) await click(row('Density').querySelector<HTMLElement>('[data-tree-toggle]')!);
  await until(() => row('2Fo-Fc'));
  await click(row('2Fo-Fc'));
  await until(() => inspector()?.querySelector('[data-density-channel="2fo-fc"]'));
};
const channel = async (name: string) => {
  const r = await (
    plugin.commands as unknown as {
      run(id: string, a: object): Promise<{ value?: { channels: { name: string; level: number }[] } }>;
    }
  ).run('volume.get-streaming', { structure: plugin.models.scene.roots.value[0].id });
  return r.value!.channels.find((c) => c.name === name)!;
};
const type = async (input: HTMLInputElement, text: string) => {
  input.focus();
  input.value = text;
  input.dispatchEvent(new Event('input', { bubbles: true }));
  input.dispatchEvent(new KeyboardEvent('keydown', { key: 'Enter', bubbles: true, cancelable: true }));
  flush();
  await settle();
};

describe('Density streaming in Scene', () => {
  it('streamed: each channel a level row under its histogram, its value in the unit, typed one step', async () => {
    // every channel's level in σ beside its histogram: 2Fo-Fc's, Fo-Fc's two (the negative one too)
    expect(defaults).toEqual(['1.5', '3', '−3']);
    // typed: one step, the stream's level, the marker moved with it
    const negative = () => inspector().querySelector<HTMLElement>('[data-density-level="fo-fc(-ve)"]')!;
    await type(field('fo-fc(-ve)'), '-3');
    // the other unit as its description (σ 0.25 about 0: −3 σ is −0.75)
    expect(negative().textContent).toContain('−0.75');
    // in map units: the fields and the markers in the unit chosen
    // (the unit is every level's: one switch, on the first histogram)
    expect(section('Fo-Fc').querySelector('[role="radio"]')).toBeNull();
    section('2Fo-Fc').querySelector<HTMLElement>('[role="radio"][aria-label="Absolute values"]')!.click();
    flush();
    expect(field('fo-fc(-ve)').value).toBe('−0.75');
    expect(negative().textContent).toContain('−3.00 σ');
    section('2Fo-Fc').querySelector<HTMLElement>('[role="radio"][aria-label="σ from the mean"]')!.click();
    flush();

    const before = steps();
    await type(field('fo-fc(-ve)'), '-2.5');
    await until(() => field('fo-fc(-ve)').value === '−2.5');
    expect(steps()).toBe(before + 1);
    expect((await channel('fo-fc(-ve)')).level).toBe(-2.5);
    expect(marker('Fo-Fc(−ve)').getAttribute('aria-valuenow')).toBe('-2.5');
    // text that is no number: nothing runs, the field shows the level again
    await type(field('fo-fc(-ve)'), 'abc');
    expect(field('fo-fc(-ve)').value).toBe('−2.5');
    expect(steps()).toBe(before + 1);
  });

  it('what is changed most first: the levels, then the region; a name said once', async () => {
    const text = inspector().textContent!;
    expect(text.indexOf('2Fo-Fc')).toBeLessThan(text.indexOf('Detail'));
    expect(text.indexOf('Fo-Fc(')).toBeLessThan(text.indexOf('Detail'));
    // one channel's level under its own histogram: the histogram has the name
    expect(inspector().querySelector('[data-density-level="2fo-fc"]')!.textContent).toMatch(/^Level/);
    expect(inspector().querySelector('[data-density-level="fo-fc(-ve)"]')!.textContent).toMatch(/^Fo-Fc/);
  });

  it("the region's histogram in each well; a new region (the focus moved) draws its own", async () => {
    const path = (title: string) => section(title).querySelector('path')!.getAttribute('d') ?? '';
    await until(() => path('2Fo-Fc') !== '');
    const first = path('2Fo-Fc');
    expect(path('Fo-Fc')).not.toBe('');
    // the focus moves (not the Density's run): the stream reads a new region, the well follows it
    const structure = plugin.models.scene.roots.value[0].id;
    const component = plugin.models.scene.children(structure, 'components').value[0];
    const read = regions;
    await plugin.commands.run('focus.set', { target: `@${component.id}` } as never);
    await until(() => regions > read);
    await settle();
    await until(() => path('2Fo-Fc') !== first);
  });

  it("a channel's marker dragged: live, the field with it, one step at the release", async () => {
    const plot = plotOf('2Fo-Fc');
    plot.getBoundingClientRect = () => ({ left: 0, top: 0, width: 200, height: 48 }) as DOMRect;
    const at = (type: string, x: number) =>
      plot.dispatchEvent(
        new PointerEvent(type, {
          bubbles: true,
          cancelable: true,
          clientX: x,
          clientY: 10,
          button: 0,
          buttons: 1,
          pointerId: 1,
        }),
      );
    const before = steps();
    // 150 of 200 px over −1 … 1: 0.5, 2 σ
    at('pointerdown', 150);
    flush();
    await settle();
    expect(field('2fo-fc').value).toBe('2');
    at('pointermove', 160);
    flushFrame();
    await settle();
    // the same control, the field with the marker; nothing run yet (each run is a request)
    expect(plot.isConnected).toBe(true);
    expect(field('2fo-fc').value).toBe('2.4');
    expect(steps()).toBe(before);
    at('pointermove', 170);
    flushFrame();
    at('pointerup', 170);
    await settle();
    await until(() => field('2fo-fc').value === '2.8');
    expect(steps()).toBe(before + 1);
    expect((await channel('2fo-fc')).level).toBeCloseTo(2.8, 5);
  });

  it("a channel's Opacity scrubbed in its form: the same slider through every move, one step, the stream's value", async () => {
    await pickChannel();
    const form = () => inspector().querySelector<HTMLElement>('[data-density-channel="2fo-fc"]')!;
    const opacity = () =>
      [...form().querySelectorAll<HTMLInputElement>('input[type=range]')].find((r) => r.max === '1')!;
    const range = opacity();
    const section = form();
    const before = steps();
    range.dispatchEvent(new Event('pointerdown', { bubbles: true }));
    for (let i = 1; i <= 20; i++) {
      range.value = String(0.3 + i * 0.02);
      range.dispatchEvent(new Event('input', { bubbles: true }));
      flushFrame();
      await microtasks();
      // the control under the pointer is the one pressed, its section too (nothing remade, nothing scrolled away)
      expect(opacity()).toBe(range);
      expect(form()).toBe(section);
    }
    range.dispatchEvent(new Event('pointerup', { bubbles: true }));
    range.dispatchEvent(new Event('change', { bubbles: true }));
    await settle();
    expect(opacity()).toBe(range);
    expect(range.value).toBe('0.7');
    expect(steps()).toBe(before + 1);
    expect(((await channel('2fo-fc')) as unknown as { opacity: number }).opacity).toBeCloseTo(0.7, 5);
  });

  it('the Radius scrubbed: the stream follows, one step, Escape the one before; a channel’s color dragged: one step', async () => {
    await pickDensity();
    const radius = [...inspector().querySelectorAll<HTMLInputElement>('input[type=range]')].find(
      (r) => r.max === '50',
    )!;
    const structure = plugin.models.scene.roots.value[0].id;
    const streamed = async () =>
      (
        (await plugin.commands.run('volume.get-streaming' as never, { structure } as never)) as unknown as {
          value: { radius: number };
        }
      ).value.radius;
    const was = await streamed();
    const to = async (v: number) => {
      radius.value = String(v);
      radius.dispatchEvent(new Event('input', { bubbles: true }));
      flushFrame();
      await settle();
    };
    let before = steps();
    radius.dispatchEvent(pointer('pointerdown', { x: 0, y: 0 }));
    await to(was + 3);
    expect(await streamed()).toBe(was + 3);
    radius.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }));
    await settle();
    expect([await streamed(), Number(radius.value), steps()]).toEqual([was, was, before]);
    radius.dispatchEvent(pointer('pointerup', { x: 0, y: 0 }));
    radius.dispatchEvent(pointer('pointerdown', { x: 0, y: 0 }));
    for (const d of [1, 2, 3]) await to(was + d);
    expect(await streamed()).toBe(was + 3);
    radius.dispatchEvent(pointer('pointerup', { x: 0, y: 0 }));
    await settle();
    expect([await streamed(), steps()]).toEqual([was + 3, before + 1]);

    before = steps();
    const tile = inspector().querySelector<HTMLElement>('[data-density-level="2fo-fc"] button[aria-haspopup=dialog]')!;
    await click(tile);
    const strip = document.querySelector<HTMLElement>('[role=dialog] [aria-hidden=true]:has(> span)')!;
    strip.getBoundingClientRect = () => ({ left: 0, top: 0, width: 100, height: 100 }) as DOMRect;
    strip.dispatchEvent(pointer('pointerdown', { x: 10, y: 50 }));
    for (const x of [20, 30, 40]) {
      strip.dispatchEvent(pointer('pointermove', { x, y: 50 }));
      flushFrame();
      await settle();
    }
    strip.dispatchEvent(pointer('pointerup', { x: 40, y: 50 }));
    await settle();
    expect(steps()).toBe(before + 1);
    await click(tile);
  });

  it("a channel's own inspector: its level on the histogram, the row with the drag, one step; the other level held; a line to its Density", async () => {
    await pickChannel();
    // its eye is the header's; its level and color once, no form over them
    expect(
      [...inspector().querySelectorAll('[data-density-level]')].map((e) => e.getAttribute('data-density-level')),
    ).toEqual(['2fo-fc']);
    expect(inspector().textContent).not.toContain('Shown');
    const plot = plotOf('2Fo-Fc');
    plot.getBoundingClientRect = () => ({ left: 0, top: 0, width: 200, height: 48 }) as DOMRect;
    const before = steps();
    plot.dispatchEvent(pointer('pointerdown', { x: 150, y: 10 }));
    plot.dispatchEvent(pointer('pointermove', { x: 160, y: 10 }));
    flushFrame();
    flush();
    // the row reads the same composed value, before anything ran
    expect(row('2Fo-Fc').textContent).toContain('2.40 σ');
    expect(steps()).toBe(before);
    plot.dispatchEvent(pointer('pointerup', { x: 160, y: 10 }));
    await settle();
    await until(() => steps() === before + 1);
    expect((await channel('2fo-fc')).level).toBeCloseTo(2.4, 5);
    const open = inspector().querySelector<HTMLElement>('[data-density-open]')!;
    expect(open.textContent).toMatch(/^Density: Auto, [\d.]+ Å/);
    await click(open);
    expect(row('Density').getAttribute('aria-selected')).toBe('true');
    await until(() => field('fo-fc(-ve)'));
  });

  it("a channel's color is set at its row: the picker opens, the row is not picked, one step", async () => {
    await pickDensity();
    await until(() => row('2Fo-Fc'));
    const color = async () => ((await channel('2fo-fc')) as unknown as { color: number }).color;
    const was = await color();
    const tile = row('2Fo-Fc').querySelector<HTMLElement>('button[aria-label="Color of 2Fo-Fc"]')!;
    const before = steps();
    await click(tile);
    expect(row('Density').getAttribute('aria-selected')).toBe('true');
    const strip = document.querySelector<HTMLElement>('[role=dialog] [aria-hidden=true]:has(> span)')!;
    strip.getBoundingClientRect = () => ({ left: 0, top: 0, width: 100, height: 100 }) as DOMRect;
    strip.dispatchEvent(pointer('pointerdown', { x: 70, y: 20 }));
    strip.dispatchEvent(pointer('pointermove', { x: 80, y: 30 }));
    flushFrame();
    strip.dispatchEvent(pointer('pointerup', { x: 80, y: 30 }));
    await settle();
    expect(await color()).not.toBe(was);
    expect(steps()).toBe(before + 1);
    expect(row('Density').getAttribute('aria-selected')).toBe('true');
    await click(tile);
  });

  it('picking one channel row then another never empties the inspector between them', async () => {
    if (!row('2Fo-Fc')) await click(row('Density').querySelector<HTMLElement>('[data-tree-toggle]')!);
    await until(() => row('Fo-Fc(+ve)'));
    await click(row('2Fo-Fc'));
    let empty = false;
    const watcher = new MutationObserver(() => {
      if (scene().textContent?.includes('Pick a row to see it here.')) empty = true;
    });
    watcher.observe(scene(), { childList: true, subtree: true, characterData: true });
    row('Fo-Fc(+ve)').click();
    flush();
    for (let i = 0; i < 6; i++) {
      await microtasks();
      await new Promise((r) => setTimeout(r, 0));
      flush();
    }
    await settle();
    watcher.disconnect();
    expect(empty).toBe(false);
    expect(inspector().textContent).toContain('Fo-Fc');
    // the Density picked again: the tests run in any order
    await pickDensity();
  });

  it("a channel's header eye is its stream's, as its row's: off and on again; its kind in words", async () => {
    await until(() => row('2Fo-Fc'));
    await click(row('2Fo-Fc'));
    await until(() => inspector().textContent?.includes('Density channel'));
    const eye = (root: HTMLElement) => root.querySelector<HTMLButtonElement>('[data-eye]')!;
    const both = () => [eye(inspector()), eye(row('2Fo-Fc'))].map((e) => e.getAttribute('aria-pressed'));
    expect(both()).toEqual(['true', 'true']);
    await click(eye(inspector()));
    await until(() => both().every((x) => x === 'false'));
    expect((await channel('2fo-fc')) as object).toMatchObject({ on: false });
    await click(eye(inspector()));
    await until(() => both().every((x) => x === 'true'));
    // the Density picked again: the tests run in any order
    await pickDensity();
  });

  it("the header's eye is Scene's: named by its thing, pressed while streaming, off and on again by a press", async () => {
    await pickDensity();
    const eye = () => inspector().querySelector<HTMLButtonElement>('[data-eye]')!;
    expect(eye().getAttribute('aria-label')).toBe('Visibility of Density');
    expect(eye().getAttribute('aria-pressed')).toBe('true');
    await click(eye());
    await until(() => eye()?.getAttribute('aria-pressed') === 'false');
    expect(row('Density').querySelector('button[aria-pressed]')!.getAttribute('aria-pressed')).toBe('false');
    await click(eye());
    await until(() => eye()?.getAttribute('aria-pressed') === 'true' && field('fo-fc(-ve)'));
  });

  it("the focus on Density's eye stays through its row made again (streaming off, then on: ui tree §1)", async () => {
    const eye = () => row('Density').querySelector<HTMLButtonElement>('button[aria-pressed]')!;
    const density = row('Density');
    eye().focus();
    expect(document.activeElement).toBe(eye());
    // off: the row's node goes, the row is made again for its new value; the focus on the new row's eye
    eye().click();
    flush();
    await settle();
    await until(() => row('Density') !== density);
    expect(document.activeElement).toBe(eye());
    // on again: the same
    const off = row('Density');
    eye().click();
    flush();
    await settle();
    await until(() => row('Density') !== off && field('fo-fc(-ve)'));
    expect(document.activeElement).toBe(eye());
  });

  it('Make the box permanent: at work from the press until it is made, one press', async () => {
    await pickDensity();
    const structure = plugin.models.scene.roots.value[0].id;
    const run = plugin.commands.run.bind(plugin.commands) as (id: string, ...rest: unknown[]) => Promise<unknown>;
    await run('volume.set-streaming', { structure, view: 'selection' });
    const button = () => inspector().querySelector<HTMLButtonElement>('[data-density-boxify]')!;
    await until(button);
    let asked = 0;
    let free = () => {};
    const spy = vi.spyOn(plugin.commands, 'run').mockImplementation(((id: string, ...rest: unknown[]) => {
      if (id !== 'volume.boxify-streaming') return run(id, ...rest);
      asked++;
      return new Promise((r) => (free = () => r({ ok: false, code: 'failed', message: 'held' })));
    }) as never);
    try {
      button().click();
      flush();
      expect(button().getAttribute('aria-busy')).toBe('true');
      await microtasks();
      button().click();
      await microtasks();
      expect(asked).toBe(1);
      free();
      await until(() => button().getAttribute('aria-busy') !== 'true');
    } finally {
      spy.mockRestore();
    }
  });
});

describe('a density not read', () => {
  it('a first read that fails: the row is there and says why, Retry reads again; an entry with none has no row', async () => {
    const off = await testStructPlugin({
      features: DefaultStructPluginSpec().features,
      replace: true,
      config: { volume: { streaming: { server: 'fixture:ds' } } },
    });
    await load1cbs(off);
    const structure = off.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
    const answers: { of?: () => Promise<unknown> } = {};
    const asking = {
      ...off,
      commands: {
        ...off.commands,
        transactions: off.commands.transactions,
        run: (id: string, ...a: unknown[]) =>
          id === 'volume.get-streaming' && answers.of ? answers.of() : (off.commands.run as any)(id, ...a),
        get: (id: string) => off.commands.get(id),
      },
      models: { ...off.models, density: { state: new State(new Map()) } },
    } as unknown as StructPlugin;
    const failing = async () => ({ ok: false, code: 'failed', message: 'the server is away' });
    answers.of = failing;
    const tree = new SceneTreeModel({ plugin: asking, run: (id, a = {}) => (asking.commands.run as any)(id, a) });
    const density = () => tree.rows.value.find((r) => r.type === 'density');
    const stop = tree.rows.subscribe(() => {});
    try {
      await until(() => tree.volumes.density && tree.rowOf(`density:${structure}`));
      expect(tree.facts(density()!).value).toBe('could not be read: the server is away');
      const actions = () => (tree.menu(density()!) as { id: string; label: unknown }[]).map((i) => i.id);
      expect(actions()).toContain('core.density.retry');
      expect(actions()).not.toContain('core.density.stream');
      // its inspector says why once, above the one Retry
      tree.pickNode(density()!.key);
      const el = document.createElement('div');
      const undraw = render(() => <DensityOr tree={tree} fallback={() => null} />, el);
      await until(() => el.textContent?.includes('Retry'));
      expect(el.textContent!.match(/the server is away/g)).toHaveLength(1);
      expect(el.textContent!.match(/Retry/g)).toHaveLength(1);
      expect(el.textContent!.indexOf('the server is away')).toBeLessThan(el.textContent!.indexOf('Retry'));
      undraw();
      // a structure whose file has no map: the same failed read is nothing to miss
      const node = off.models.scene.roots.value.find((n) => n.id === structure)!;
      expect(tree.volumes.density!.split(node, [], false, () => {}).streamed).toBe(false);
      // the answer in: none to stream, no row
      const none = { structure, offered: false, on: false, state: 'off', details: [], channels: [] };
      answers.of = async () => {
        (asking.models as any).density.state.set(new Map([[structure, none]]));
        return { ok: true, value: none };
      };
      const retry = tree.menu(density()!).find((i: any) => i.id === 'core.density.retry') as any;
      await retry.run();
      await until(() => !density());
    } finally {
      stop.unsubscribe();
      tree.dispose();
      await off.dispose();
    }
  });
});
