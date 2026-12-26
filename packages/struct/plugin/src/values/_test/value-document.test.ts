/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { afterEach, describe, expect, it } from 'vitest';
import type { StructPluginInternals } from '../../plugin.js';
import { DefaultStructPluginSpec } from '../../spec-default.js';
import { densityServerCif, recordingAssets, testStructPlugin } from '../../testing.js';
import { Crn, mvsj } from '../../_test/cued-assets.js';
import { type DocumentPlugin, documentPlugin, part, structure } from '../../features/mvs/_test/document-kit.js';
import { densityHeader } from '../../features/volume/_test/fixtures.js';

// `plugin.value` of what a document made, and of a streamed map (plugin › Values).

const Blob = 'https://files.test/volume-blob.ccp4';
/** A page's document: a map at `level` and a ligand's picture in `color`, each named. */
const page = (level: number, color: string) =>
  mvsj(
    {
      kind: 'download',
      params: { url: Blob },
      ref: 'my-map',
      children: [
        {
          kind: 'parse',
          params: { format: 'map' },
          children: [
            {
              kind: 'volume',
              params: {},
              children: [
                {
                  kind: 'volume_representation',
                  params: { type: 'isosurface', relative_isovalue: level },
                  children: [{ kind: 'color', params: { color: 'gray' } }],
                },
              ],
            },
          ],
        },
      ],
    },
    structure(Crn, [{ ...part(1, color), ref: 'my-ligand' }]),
  );

describe('of a document', () => {
  let d: DocumentPlugin;
  afterEach(() => d?.p.dispose());

  it('by the name it gave; a person’s stays over an update until the document says that value differently', async () => {
    d = await documentPlugin();
    const level = d.p.value('my-map', 'isovalue');
    const color = d.p.value('my-ligand', 'color');
    expect(level.status.value).toBe('absent');
    await d.say(page(1, 'red'));
    expect([level.value.value, color.value.value]).toEqual([1, '#ff0000']);
    await level.set(2.5);
    // another value: the level is still the person's
    await d.say(page(1, 'blue'));
    expect([level.value.value, color.value.value]).toEqual([2.5, '#0000ff']);
    await color.set('green');
    // the document says another level: that is the level, the color still the person's
    await d.say(page(1.5, 'blue'));
    expect([level.value.value, color.value.value]).toEqual([1.5, '#008000']);
    level.dispose();
    color.dispose();
  });

  it('an update in the middle of a drag waits for nothing and takes nothing: the level let go of is the level', async () => {
    d = await documentPlugin();
    await d.say(page(1, 'red'));
    const level = d.p.value('my-map', 'isovalue');
    level.onChange(2);
    await d.say(page(1, 'blue'));
    level.onChange(2.2);
    expect(await level.commit()).toEqual({ ok: true });
    expect(level.value.value).toBe(2.2);
    level.dispose();
  });
});

describe('of a story', () => {
  let d: DocumentPlugin;
  afterEach(() => d?.p.dispose());
  const step = (key: string, name: string, color: string) => ({
    root: { kind: 'root', children: [structure(Crn, [{ ...part(1, color), ref: name }])] },
    metadata: { key, linger_duration_ms: 1000 },
  });
  const story = () =>
    JSON.stringify({
      kind: 'multiple',
      metadata: { version: '1', timestamp: '2026-01-01' },
      snapshots: [step('one', 'my-ligand', 'red'), step('two', 'my-ligand', 'blue'), step('three', 'other', 'blue')],
    });

  it('a step that names it otherwise has it no more; back, it is there; a drag is of its own step', async () => {
    d = await documentPlugin({ file: ['files.test'] });
    const r = await d.p.api.data.loadMvs({ data: story(), camera: 'keep' });
    if (!r.ok) throw new Error(r.message);
    await d.p.settle();
    const mine = d.p.value('my-ligand', 'color');
    const other = d.p.value('other', 'color');
    expect([mine.value.value, other.status.value]).toEqual(['#ff0000', 'absent']);
    const go = async (key: string) => {
      await d.run('snapshot.apply', { key });
      await d.p.settle();
    };
    await go('two');
    expect(mine.value.value).toBe('#0000ff');
    await go('three');
    expect([mine.status.value, other.value.value]).toEqual(['absent', '#0000ff']);
    await go('two');
    expect([mine.value.value, other.status.value]).toEqual(['#0000ff', 'absent']);
    await go('one');
    mine.onChange('green');
    await go('two');
    mine.onChange('teal');
    expect(await mine.commit()).toMatchObject({ ok: false, code: 'struct.value.cancelled' });
    expect(mine.value.value).toBe('#0000ff');
    for (const v of [mine, other]) v.dispose();
  });

  it('a panel’s own row dragged over a step writes nothing into the next: neither its rest nor what it was before', async () => {
    d = await documentPlugin({ file: ['files.test'] });
    const r = await d.p.api.data.loadMvs({ data: story(), camera: 'keep' });
    if (!r.ok) throw new Error(r.message);
    await d.p.settle();
    const { p } = d;
    const cells = p.host.engine.state.data.cells;
    const picture = () => [...cells.keys()].find((ref) => p.models.scene.get(ref)?.kind === 'representation')!;
    const colorOf = () => (cells.get(picture())!.transform.params as any).colorTheme;
    const typeOf = () => (cells.get(picture())!.transform.params as any).type.name;
    const update = 'representation.update';
    const tx = p.models.scene.editParam(picture(), `type:${typeOf()}/alpha`, update, () => p.commands as never);
    const eye = p.models.scene.edit(picture(), 'visible', () => p.commands as never);
    tx.update(0.5);
    eye.update(false);
    await d.run('snapshot.apply', { key: 'two' });
    await p.settle();
    const [color, params] = [colorOf(), JSON.stringify(cells.get(picture())!.transform.params)];
    expect([tx.phase, eye.phase]).toEqual(['cancelled', 'cancelled']);
    tx.update(0.2);
    expect(await tx.commit()).toMatchObject({ ok: false, phase: 'cancelled' });
    await p.settle();
    expect(colorOf()).toEqual(color);
    expect(JSON.stringify(cells.get(picture())!.transform.params)).toBe(params);
    expect(cells.get(picture())!.state.isHidden).toBeFalsy();
    expect(p.commands.transactions.pending.value).toBe(0);
  });
});

describe('of a streamed map', () => {
  let p: StructPluginInternals;
  afterEach(() => p?.dispose());

  it('its channels by their names; the level is sent when it is let go of, and shown in the panel at once', async () => {
    const recorded = recordingAssets((url) => {
      if (url === 'fixture:ds/x-ray/1cbs') return JSON.stringify(densityHeader());
      if (url.startsWith('fixture:ds/x-ray/1cbs/')) return densityServerCif({ n: 5 });
      return undefined;
    });
    p = (await testStructPlugin({
      features: DefaultStructPluginSpec().features,
      replace: true,
      config: { volume: { streaming: { server: 'fixture:ds' } } },
      assets: recorded,
    })) as StructPluginInternals;
    const level = p.value('density', 'isovalue');
    const cif = readFileSync(new URL('../../../../../../data/examples/1cbs_updated.cif', import.meta.url), 'utf8');
    const loaded = await p.api.data.loadData({ data: cif, format: 'mmcif' }, { origin: 'host' });
    if (!loaded.ok) throw new Error(loaded.message);
    const [ref] = (loaded.value as { structures: string[] }).structures;
    await p.commands.run('volume.set-streaming', { structure: ref } as never, { origin: 'person' });
    await p.settle();
    // two or three maps: which, by their names
    const names = [...level.message.value!.matchAll(/'([^']+)'/g)].map((m) => m[1]).slice(1);
    expect(names.length).toBeGreaterThan(1);
    const one = p.value(names[0], 'isovalue');
    const color = p.value(names[0], 'color');
    expect(one.status.value).toBe('ready');
    const channel = () => {
      const all = p.models.density.state.value.get(ref)!.channels;
      return all.find((c) => c.name === '2fo-fc')!;
    };
    expect(one.value.value).toBeCloseTo(channel().level, 3);
    const steps = p.models.history.steps.value.length;
    one.onChange(2);
    one.onChange(2.1);
    expect(channel().level).toBeCloseTo(2.1, 5);
    expect(await one.commit()).toEqual({ ok: true });
    expect(p.models.history.steps.value.length).toBe(steps + 1);
    expect(await color.set('teal')).toEqual({ ok: true });
    expect([color.value.value, channel().color]).toEqual(['#008080', 0x008080]);
    for (const v of [level, one, color]) v.dispose();
  });
});
