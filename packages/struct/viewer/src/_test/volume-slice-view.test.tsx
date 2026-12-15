/** @jsxImportSource @molstar/ui/dom */
// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A slice's plane in a volume representation's body (viewer › Volume › Inspector) over a real plugin: Position scrubbed.

import { State } from '@molstar/core/reactive';
import type { StructPlugin } from '@molstar/struct-plugin';
import { ccp4Map } from '@molstar/struct-plugin/testing';
import { flushFrame, render } from '@molstar/ui/dom';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { type NodeInspector, SceneInspectorModel } from '../views/scene/scene-inspector.js';
import { VolumeReprBody } from '../views/volume/volume-view.js';
import { VolumeRows } from '../views/volume/volume-rows.js';
import { defaultPlugin, microtasks } from './fixture.js';

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await defaultPlugin();
});
afterAll(async () => {
  await plugin?.dispose();
});

const run = (id: string, args: object = {}, options?: { gesture?: string }) =>
  (plugin.commands as unknown as { run(id: string, a: object, o: object): Promise<never> }).run(id, args, {
    origin: 'person',
    ...options,
  });

describe("a slice's Position scrubbed", () => {
  it('the same slider through every move, each move drawn, one step at the release', async () => {
    const r = await plugin.api.data.loadVolume({ file: ccp4Map('blob.ccp4') }, { origin: 'host' });
    if (!r.ok) throw new Error(r.message);
    const ref = r.value!.made.find((m) => m.kind === 'volume-representation')!.ref;
    const picked = new State<string | undefined>(ref);
    const model = new SceneInspectorModel({ plugin, run }, picked);
    const rows = new VolumeRows({ plugin, run }, new State<'sigma' | 'absolute'>('sigma'));
    const settle = async () => {
      await plugin.settle();
      for (let k = 0; k < 4; k++) await model.reading;
      await plugin.settle();
      await microtasks();
    };
    await settle();
    const i = model.current.value as NodeInspector;
    i.setType('slice');
    await settle();
    const el = document.createElement('div');
    document.body.append(el);
    const dispose = render(() => <VolumeReprBody i={i} rows={rows} run={run} />, el);
    try {
      flushFrame();
      const position = () => el.querySelector<HTMLInputElement>('input[type=range]')!;
      const range = position();
      expect(range).toBeTruthy();
      const dimension = () =>
        (
          (
            plugin as unknown as { host: { engine: { state: { data: { cells: Map<string, any> } } } } }
          ).host.engine.state.data.cells.get(ref)!.transform.params as { type: { params: { dimension: unknown } } }
        ).type.params.dimension;
      const steps = plugin.models.history.steps.value.length;
      range.dispatchEvent(new Event('pointerdown', { bubbles: true }));
      for (const v of ['3', '5', '7']) {
        range.value = v;
        range.dispatchEvent(new Event('input', { bubbles: true }));
        flushFrame();
        await settle();
        expect(position()).toBe(range);
        expect(dimension()).toEqual({ name: 'x', params: +v });
      }
      range.dispatchEvent(new Event('pointerup', { bubbles: true }));
      range.dispatchEvent(new Event('change', { bubbles: true }));
      await plugin.commands.transactions.idle();
      await settle();
      expect(position()).toBe(range);
      expect(dimension()).toEqual({ name: 'x', params: 7 });
      expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    } finally {
      dispose();
      el.remove();
      model.dispose();
    }
  });
});
