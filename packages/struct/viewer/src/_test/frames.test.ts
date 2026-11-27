/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import type { StructPlugin } from '@molstar/struct-plugin';
import { SceneTreeModel } from '../views/scene/scene-tree.js';
import { frameText, framesTimeline } from '../views/trajectory/frames.js';
import { defaultPlugin, load1cbs } from './fixture.js';

// The frame row as data (viewer › Trajectory): the row first under a structure with frames (EC-110: one frame, none),
// its timeline over the plugin's frames model, every press a command.

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await defaultPlugin();
});
afterAll(async () => {
  await plugin?.dispose();
});
const disposers: (() => void)[] = [];
afterEach(async () => {
  for (const d of disposers.splice(0)) d();
  await plugin.commands.run('trajectory.stop');
  await plugin.commands.run('session.clear', { confirm: true });
  await plugin.settle();
});

const run = (id: string, args: object = {}) =>
  (plugin.commands as unknown as { run(id: string, args: object): Promise<never> }).run(id, args);

const file = (name: string) => ({
  name: name.split('/').pop()!,
  bytes: new Uint8Array(readFileSync(resolve(import.meta.dirname, '../../../../../data/examples', name))),
});

async function loadProtein() {
  const r = await plugin.api.data.loadTrajectory({
    model: { file: file('trajectory/protein.pdb') },
    coordinates: { file: file('trajectory/protein.dcd') },
  });
  if (!r.ok) throw new Error(r.message);
  await plugin.settle();
  return r.value.structures[0];
}

async function tree() {
  const m = new SceneTreeModel({ plugin, run });
  disposers.push(() => m.dispose());
  await plugin.settle();
  for (let i = 0; i < 4; i++) await Promise.resolve();
  return m;
}

describe('the frame row', () => {
  it('first under a structure with frames; none for one frame (EC-110)', async () => {
    const s = await loadProtein();
    const m = await tree();
    const rows = m.rows.value;
    const at = rows.findIndex((r) => r.type === 'node' && r.id === s);
    expect(rows[at + 1]).toMatchObject({ type: 'group', group: 'trajectory', structure: s });
    await plugin.commands.run('session.clear', { confirm: true });
    await load1cbs(plugin);
    const n = await tree();
    expect(n.rows.value.some((r) => r.group === 'trajectory')).toBe(false);
    // the removed trajectory's frames are let go by the tree and by the plugin's model (1CBS's alone held)
    expect(m.framed.count).toBe(1);
    expect((plugin.models.frames as unknown as { size: number }).size).toBe(1);
  });

  it('an NMR ensemble (its models) and an MD trajectory (its coordinates): a frame row each, the Sequence node each', async () => {
    const nmr = await plugin.api.data.loadData(
      {
        data: readFileSync(resolve(import.meta.dirname, '../../../../../data/examples/1grm_updated.cif'), 'utf8'),
        format: 'mmcif',
      },
      { origin: 'host' },
    );
    if (!nmr.ok) throw new Error(nmr.message);
    const md = await loadProtein();
    const ensemble = nmr.value.structures[0];
    await plugin.settle();
    const m = await tree();
    const groups = (s: string) => m.rows.value.filter((r) => r.structure === s).map((r) => r.group);
    expect(groups(ensemble)).toEqual(['trajectory', 'entities', 'sequence', 'components']);
    expect(groups(md).slice(0, 1)).toEqual(['trajectory']);
    // the ensemble's frames are its models (one structure a model shown at a time), the trajectory's its coordinates
    expect(plugin.models.frames.of(ensemble).value.frames).toBeGreaterThan(1);
    expect(plugin.models.frames.of(md).value.frames).toBeGreaterThan(1);
    expect(plugin.models.frames.of(ensemble).value.frames).not.toBe(plugin.models.frames.of(md).value.frames);
  });

  it('its timeline: the frame and count followed; a seek is set-frame, play and pause trajectory.play and stop', async () => {
    const s = await loadProtein();
    const t = framesTimeline(plugin, s, run)!;
    const frames = t.count!.value;
    expect(frames).toBeGreaterThan(1);
    expect(t.index!.value).toBe(0);
    expect(frameText(plugin.models.frames.of(s).value)).toBe(`Model 1 of ${frames}`);
    const ran: string[] = [];
    const sub = plugin.events.command.subscribe((e) => ran.push(e.id));
    t.seek!(4);
    await plugin.settle();
    expect(t.index!.value).toBe(4);
    t.togglePlay();
    await plugin.settle({ frames: false });
    expect(t.playing.value).toBe(true);
    t.togglePlay();
    await plugin.settle({ frames: false });
    expect(t.playing.value).toBe(false);
    sub.unsubscribe();
    expect(ran).toEqual(['trajectory.set-frame', 'trajectory.play', 'trajectory.stop']);
  });

  it("a pick shows its inspector (the picked key the structure's frame row)", async () => {
    const s = await loadProtein();
    const m = await tree();
    m.pick(m.rows.value.find((r) => r.group === 'trajectory')!);
    expect(m.picked.value).toBe(`${s}/trajectory`);
    await plugin.commands.run('session.clear', { confirm: true });
    await plugin.settle();
    // the structure gone, nothing picked (EC-37)
    expect(m.picked.value).toBeUndefined();
  });
});
