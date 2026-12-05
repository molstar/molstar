/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { setImmediate } from 'node:timers/promises';
import { fileURLToPath } from 'node:url';
import { State } from '@molstar/core/reactive';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { afterEach, describe, expect, it } from 'vitest';
import { KinemagePanelModel } from '../struct/panel-model.js';
import { Kinemage, type KinemageInfo, type KinemageModel } from '../struct-plugin.js';

// The Kinemage panel's model (the package's `_spec`, Viewer part), headless: crambin's kinemage (`1crn.kin`) as the
// author's screenshot shows it, its presses, eyes, menus and Next frame running the commands.

const Crambin = readFileSync(
  fileURLToPath(new globalThis.URL('../../../../../data/examples/1crn.kin', import.meta.url).href),
  'utf8',
);

let plugin: StructPlugin | undefined;
afterEach(async () => {
  await plugin?.dispose();
  plugin = undefined;
});

const settle = async () => {
  await plugin?.settle();
  await setImmediate();
};

async function openPlugin() {
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [Kinemage],
  });
}
async function loadKin(text = Crambin, name = '1crn.kin') {
  const r = await plugin!.api.data.loadFiles({ files: [{ name, bytes: new TextEncoder().encode(text) }] });
  if (!r.ok) throw new Error(r.message);
  await settle();
}
const kinemages = () => (plugin!.models.ext as unknown as Record<string, KinemageModel>).kinemage.kinemages;

describe('the Kinemage panel model (headless)', () => {
  it("draws the screenshot's tree: Views, Frames with their groups, Masters, the other groups", async () => {
    await openPlugin();
    await loadKin();
    const runs: [string, object][] = [];
    const m = new KinemagePanelModel(kinemages(), (id, args) => {
      runs.push([id, args]);
      return plugin!.commands.run(id as never, args as never);
    });
    const line = () =>
      m.rows.value.map((r) => `${'  '.repeat(r.level)}${r.label}${r.description ? ` (${r.description})` : ''}`);
    expect(line()).toEqual([
      '1crn.cif (3 groups · 5 masters · 4 views)',
      '  Views (4 saved)',
      '    Overview',
      '    Disulfide Cys3-Cys40',
      '    Disulfide Cys4-Cys32',
      '    Disulfide Cys16-Cys26',
      '  Frames (1crn · 1 of 2)',
      '    1crn (3 subgroups)',
      '    CA trace',
      '  Masters (5 of 5 on)',
      '    mainchain',
      '    sidechain',
      '    disulfides',
      '    Calphas',
      '    dots',
      '  SG dots',
    ]);
    // a group opens on its subgroups
    const crn = m.rows.value.find((r) => r.label === '1crn' && r.type === 'group')!;
    m.setOpen(crn, true);
    expect(line().slice(7, 11)).toEqual([
      '    1crn (3 subgroups)',
      '      mainchain',
      '      sidechain',
      '      disulfides',
    ]);
    // Next frame (one sequence: no question), its row says the frame; busy while it runs
    const step = m.nextFrame();
    expect(m.pending.busy('next-frame').value).toBe(true);
    await step;
    await settle();
    expect(m.pending.busy('next-frame').value).toBe(false);
    expect(m.rows.value.find((r) => r.type === 'frames')?.description).toBe('CA trace · 2 of 2');
    // a frame's group pressed shows that frame; a master's eye turns it off
    await m.pick(crn);
    await settle();
    expect(m.rows.value.find((r) => r.type === 'frames')?.description).toBe('1crn · 1 of 2');
    const dots = m.rows.value.find((r) => r.type === 'master' && r.label === 'dots')!;
    await m.toggle(dots);
    await settle();
    expect(m.rows.value.find((r) => r.type === 'masters')?.description).toBe('4 of 5 on');
    // a view pressed goes to it; the Frames row's menu steps both ways
    await m.pick(m.rows.value.find((r) => r.type === 'view' && r.label === 'Overview')!);
    expect(runs.at(-1)).toEqual(['kinemage.go-to-view', { view: '1', kinemage: crn.kinemage }]);
    const menu = m.menu(m.rows.value.find((r) => r.type === 'frames')!).map((i) => i.label);
    expect(menu).toEqual(['Previous frame', 'Next frame']);
    const off = m.rows.value.find((r) => r.type === 'master' && r.label === 'dots')!;
    expect(m.menu(off).map((i) => i.label)).toEqual(['Turn on']);
  });

  it('asks which sequence Next frame steps when there are several', () => {
    const info = (ref: string): KinemageInfo => ({
      ref,
      index: 1,
      title: ref,
      views: [],
      frames: [{ sequence: 'animate', groups: ['a', 'b'], current: 0 }],
      masters: [],
      groups: [],
      subgroups: [],
    });
    const m = new KinemagePanelModel(new State([info('one'), info('two')]), async () => undefined);
    expect(m.steps.value.map((s) => s.label)).toEqual(['one › Frames', 'two › Frames']);
    expect(m.nextFrame()).toBeUndefined();
  });

  it("lists a nobutton group's subgroups without the group, and an indent master a level deeper (v5's panel)", async () => {
    await openPlugin();
    await loadKin(
      [
        '@kinemage 1',
        '@master {a}',
        '@master {b} indent',
        '@group {Hidden} nobutton',
        '@subgroup {first}',
        '@dotlist {d1} master={a}',
        '{p} 1,1,1',
        '@subgroup {second}',
        '@dotlist {d2} master={b}',
        '{q} 2,2,2',
        '',
      ].join('\n'),
      'small.kin',
    );
    const m = new KinemagePanelModel(kinemages(), async () => undefined);
    expect(m.rows.value.map((r) => [r.level, r.type, r.label])).toEqual([
      [0, 'kinemage', 'Kinemage'],
      [1, 'masters', 'Masters'],
      [2, 'master', 'a'],
      [3, 'master', 'b'],
      [1, 'subgroup', 'first'],
      [1, 'subgroup', 'second'],
    ]);
  });
});
