/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import type { StructExtension, StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { hemeCif, testStructPlugin } from '@molstar/struct-plugin/testing';
import { afterEach, describe, expect, it } from 'vitest';
import { Kinemage, type KinemageInfo, type KinemageModel } from '../struct-plugin.js';
import * as Kinemages from '../struct/kinemages.js';
import { Kin } from './kin-fixture.js';

// Kinemage's commands (the package's `_spec`, Commands) on crambin's kinemage (the repository's `1crn.kin`: four views,
// two animate frames, five masters, three groups): the listing, the views through the camera, the frames, the masters
// and the groups as steps an undo takes back, the shapes' nodes kept; their failures coded.

const Crambin = readFileSync(
  fileURLToPath(new globalThis.URL('../../../../../data/examples/1crn.kin', import.meta.url).href),
  'utf8',
);

/** The engine, for the tests only: the shapes' provider nodes. */
type Cell = { transform: { transformer: { id: string }; ref: string; parent: string }; obj?: { data: unknown } };
let engine: { state: { data: { cells: Map<string, Cell> } } } | undefined;
const Probe: StructExtension = {
  id: 'test-engine-probe',
  title: 'The engine, for the test',
  engineHook(ctx) {
    engine = ctx.engine as never;
  },
};
const linesData = () =>
  [...engine!.state.data.cells.values()].find((c) =>
    c.transform.transformer.id.endsWith('sb-kinemage-shape-lines-provider'),
  )?.obj?.data;

/** The lines drawn: the groups of the representation under the lines' provider. */
const linesDrawn = () => {
  const cells = [...engine!.state.data.cells.values()];
  const provider = cells.find((c) => c.transform.transformer.id.endsWith('sb-kinemage-shape-lines-provider'))!;
  const repr = cells.find((c) => c.transform.parent === provider.transform.ref);
  return (repr?.obj?.data as { repr: { groupCount: number } }).repr.groupCount;
};

let plugin: StructPlugin | undefined;
afterEach(async () => {
  await plugin?.dispose();
  plugin = undefined;
});

async function open(text = Crambin, name = '1crn.kin') {
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [Kinemage, Probe],
  });
  const r = await plugin.api.data.loadFiles({ files: [{ name, bytes: new TextEncoder().encode(text) }] });
  if (!r.ok) throw new Error(r.message);
  await plugin.settle();
  return plugin;
}

const model = (p: StructPlugin) => (p.models.ext as Record<string, KinemageModel>).kinemage;
const first = (p: StructPlugin): KinemageInfo => model(p).kinemages.value[0];
const run = async (p: StructPlugin, id: string, args: object) => {
  const r = await p.commands.run(id as never, args as never);
  await p.settle();
  return r;
};

describe('Kinemage commands (Struct*)', () => {
  it('lists the kinemage: its views, frames, masters and groups', async () => {
    const p = await open();
    const r = await run(p, 'kinemage.list', {});
    expect(r.ok).toBe(true);
    const k = (r as { value: { kinemages: KinemageInfo[] } }).value.kinemages[0];
    expect(k).toEqual(first(p));
    expect(k.title).toBe('1crn.cif');
    expect(k.views.map((v) => v.name)).toEqual([
      'Overview',
      'Disulfide Cys3-Cys40',
      'Disulfide Cys4-Cys32',
      'Disulfide Cys16-Cys26',
    ]);
    expect(k.frames).toEqual([{ sequence: 'animate', groups: ['1crn', 'CA trace'], current: 0 }]);
    expect(k.masters.map((m) => [m.name, m.on, m.listed])).toEqual([
      ['mainchain', true, true],
      ['sidechain', true, true],
      ['disulfides', true, true],
      ['Calphas', true, true],
      ['dots', true, true],
    ]);
    expect(k.groups.map((g) => [g.name, g.visible, g.frames ?? null])).toEqual([
      ['1crn', true, 'animate'],
      ['CA trace', false, 'animate'],
      ['SG dots', true, null],
    ]);
    expect(k.groups[0].subgroups.map((s) => s.key)).toEqual(['1crn:mainchain', '1crn:sidechain', '1crn:disulfides']);
  });

  it('steps the frames, one shown at a time; an undo takes a step back; the shapes keep their nodes', async () => {
    const p = await open();
    const roots = p.models.scene.roots.value.map((n) => n.id);
    const next = await run(p, 'kinemage.next-frame', {});
    expect(next.ok && next.value).toEqual({ frame: 'CA trace' });
    expect(first(p).frames[0].current).toBe(1);
    expect(first(p).groups.map((g) => g.visible)).toEqual([false, true, true]);
    expect(p.models.scene.roots.value.map((n) => n.id)).toEqual(roots);
    // the last wraps to the first; previous goes back
    expect((await run(p, 'kinemage.next-frame', {})).ok).toBe(true);
    expect(first(p).frames[0].current).toBe(0);
    expect((await run(p, 'kinemage.previous-frame', {})).ok).toBe(true);
    expect(first(p).frames[0].current).toBe(1);
    // set by name and by number; the frame shown already is no step
    expect((await run(p, 'kinemage.set-frame', { frame: '1crn' })).ok).toBe(true);
    expect(first(p).frames[0].current).toBe(0);
    const again = await run(p, 'kinemage.set-frame', { frame: '1' });
    expect(again.ok).toBe(true);
    expect(again.ok && again.result.changed).toBe(false);
    await p.commands.run('history.undo');
    await p.settle();
    expect(first(p).frames[0].current).toBe(1);
  });

  it('turns a master off and a group and a subgroup off, each a step its undo takes back', async () => {
    const p = await open();
    const roots = p.models.scene.roots.value.map((n) => n.id);
    const lines = linesData();
    const drawn = linesDrawn();
    expect((await run(p, 'kinemage.set-master', { name: 'sidechain', on: false })).ok).toBe(true);
    expect(first(p).masters.find((m) => m.name === 'sidechain')?.on).toBe(false);
    // the shapes follow the controller (made again under the same nodes)
    expect(p.models.scene.roots.value.map((n) => n.id)).toEqual(roots);
    expect(linesData()).toBeDefined();
    expect(linesData()).not.toBe(lines);
    // and drawn so: the representation keeps the getter it was made with, the visibility read from its data
    expect(linesDrawn()).toBeLessThan(drawn);
    expect((await run(p, 'kinemage.set-group', { name: 'SG dots', visible: false })).ok).toBe(true);
    expect(first(p).groups.find((g) => g.name === 'SG dots')?.visible).toBe(false);
    // a subgroup by its own name, when only one has it
    expect((await run(p, 'kinemage.set-group', { name: 'disulfides', visible: false })).ok).toBe(true);
    expect(first(p).groups[0].subgroups.find((s) => s.name === 'disulfides')?.visible).toBe(false);
    const same = await run(p, 'kinemage.set-master', { name: 'sidechain', on: false });
    expect(same.ok && same.result.changed).toBe(false);
    for (let i = 0; i < 3; i++) await p.commands.run('history.undo');
    await p.settle();
    expect(first(p).masters.every((m) => m.on)).toBe(true);
    expect(first(p).groups.find((g) => g.name === 'SG dots')?.visible).toBe(true);
  });

  it("goes to a view: the camera at the view's center, orthographic (no canvas: nothing to unclip, no step)", async () => {
    const p = await open();
    const steps = p.models.history.steps.value.length;
    const r = await run(p, 'kinemage.go-to-view', { view: 'disulfide cys3-cys40' });
    expect(r.ok, r.ok ? '' : r.message).toBe(true);
    expect(r.ok && r.value).toEqual({ key: '2', name: 'Disulfide Cys3-Cys40' });
    const c = p.models.camera.view().value;
    expect(c.target).toEqual([16.542, 11.678, 10.127]);
    expect(c.projection).toBe('orthographic');
    expect(p.models.history.steps.value.length).toBe(steps);
    expect((await run(p, 'kinemage.go-to-view', { view: '1' })).ok).toBe(true);
    expect(p.models.camera.view().value.target).toEqual([9.269, 9.787, 6.967]);
  });

  it('says why: nothing loaded, an unknown view, frame, master or kinemage', async () => {
    plugin = await testStructPlugin({
      features: DefaultStructPluginSpec().features,
      replace: true,
      extensions: [Kinemage],
    });
    const none = await plugin.commands.run('kinemage.list' as never, {} as never);
    expect(none.ok && none.message).toBe('No kinemage is loaded');
    await plugin.dispose();
    const p = await open();
    const fails = async (id: string, args: object, text: RegExp) => {
      const r = await run(p, id, args);
      expect(r.ok).toBe(false);
      expect(r.ok ? '' : r.message).toMatch(text);
      expect(r.ok ? '' : r.detail?.code).toBe('struct.scene.not-found');
    };
    await fails('kinemage.go-to-view', { view: 'Nowhere' }, /no view "Nowhere": Overview/);
    await fails('kinemage.set-frame', { frame: '3' }, /no frame "3": 1crn, CA trace/);
    await fails('kinemage.next-frame', { sequence: '2animate' }, /no 2animate frames/);
    await fails('kinemage.set-master', { name: 'nothing', on: false }, /no master "nothing"/);
    await fails('kinemage.set-group', { name: 'nothing', visible: false }, /"nothing", no such group/);
    await fails('kinemage.next-frame', { kinemage: '7' }, /No kinemage "7": 1\. 1crn\.cif/);
  });

  it('a kinemage without views or frames lists none (the tests’ small one)', async () => {
    const p = await open(Kin, 'test.kin');
    const k = first(p);
    expect(k.frames).toEqual([]);
    expect(k.groups.map((g) => [g.name, g.listed, g.subgroups.map((s) => [s.name, s.listed])])).toEqual([
      ['Probe', true, [['small overlap', false]]],
      ['Model', true, [['trace', true]]],
    ]);
    expect(k.masters.map((m) => m.name)).toEqual(['contacts', 'main chain']);
  });

  it('an undo restores what is drawn: a master, a frame', async () => {
    const p = await open();
    const all = linesDrawn();
    expect((await run(p, 'kinemage.set-master', { name: 'sidechain', on: false })).ok).toBe(true);
    expect(linesDrawn()).toBeLessThan(all);
    await p.commands.run('history.undo');
    await p.settle();
    expect(linesDrawn()).toBe(all);
    // the frame: the full model's lines, then the Cα trace's only, then back
    expect((await run(p, 'kinemage.next-frame', {})).ok).toBe(true);
    const trace = linesDrawn();
    expect(trace).toBeLessThan(all);
    await p.commands.run('history.undo');
    await p.settle();
    expect(linesDrawn()).toBe(all);
    await p.commands.run('history.redo');
    await p.settle();
    expect(linesDrawn()).toBe(trace);
  });

  it('a change elsewhere in the tree reads no kinemage again: the listing kept, no list scanned', async () => {
    const p = await open();
    const before = first(p);
    const scans = Kinemages.scans;
    const r = await p.api.data.loadData({ data: hemeCif(), format: 'mmcif' }, { origin: 'host' });
    expect(r.ok, r.ok ? '' : r.message).toBe(true);
    await p.settle();
    expect(first(p)).toBe(before);
    expect(Kinemages.scans).toBe(scans);
    // a step on it reads it again, its masters' scan kept
    expect((await run(p, 'kinemage.set-master', { name: 'dots', on: false })).ok).toBe(true);
    expect(first(p)).not.toBe(before);
    expect(Kinemages.scans).toBe(scans);
  });

  it("a view off the scene's center raises the clipping's radius factor as v5 did; a centered one keeps it", () => {
    const sphere = { center: [0, 0, 0], radius: 10 };
    expect(Kinemages.clipRadiusFactor(sphere, [0, 0, 0])).toBe(1);
    expect(Kinemages.clipRadiusFactor(sphere, [3, 4, 0])).toBe(1.5);
    expect(Kinemages.clipRadiusFactor(sphere, [1, 1, 1])).toBe(1.18);
    expect(Kinemages.clipRadiusFactor({ center: [0, 0, 0], radius: 0 }, [1, 0, 0])).toBeUndefined();
  });
});
