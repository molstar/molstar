/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { AreaLimits } from '@molstar/core/util/areas-in-words';
import { DefaultStructPluginSpec } from '../../default.js';
import { createStructPlugin, MinimalStructPluginSpec, type StructPlugin } from '../../index.js';
import { ScenePluginSpec } from '../../mvs.js';

// `plugin.describe()` and `plugin.describe({ can })` (plugin › Reporting › Describing).

const Cif = readFileSync(resolve(process.cwd(), 'data/examples/1crn.cif'), 'utf8');
let plugin: StructPlugin | undefined;
afterEach(async () => {
  await plugin?.dispose();
  plugin = undefined;
});

describe('what is on, of a plugin with no page', () => {
  it('says its structures and what failed, and once disposed that it is', async () => {
    const p = (plugin = await createStructPlugin(ScenePluginSpec()));
    expect(await p.describe()).toBe('Nothing is shown');
    expect(await p.api.data.loadData({ data: Cif, format: 'mmcif' })).toMatchObject({ ok: true });
    expect(await p.describe()).toMatch(/^structure: 1CRN\n  component: Polymer$/m);
    expect(await p.describe({ kan: 'x' } as never)).toMatch(/^No option kan: describe\(\) says/);
    await p.dispose();
    expect(await p.describe()).toMatch(/^Disposed/);
  }, 60_000);
});

describe('what there is', () => {
  it('all of the default composition, in its limit: every command, the words of a place, the settings', async () => {
    const p = (plugin = await createStructPlugin(DefaultStructPluginSpec()));
    const text = await p.describe({ can: true });
    expect(text.length).toBeLessThan(AreaLimits.all);
    const lines = text.split('\n');
    expect(lines[0]).toMatch(/^Mol\* \d+\.\d+\.\d+\S*, what there is in this plugin$/);
    const own = p.commands.catalogue().map((c) => c.id);
    // (one made for each preset is told at the command that takes them all)
    const left = own.filter((id) => !text.includes(id));
    expect(left.filter((id) => !/^[a-z-]+\.[a-z-]+\./.test(id))).toEqual([]);
    for (const word of [
      'places (',
      'ligand',
      'resi',
      'color themes (',
      'chain-id',
      'formats (',
      'mmcif',
      'config (',
      'history.limit',
    ])
      expect(text).toContain(word);
    // each name it says can be asked for, in its limit
    for (const line of lines) {
      const area = /^(\S.*?) \(/.exec(line)?.[1];
      if (area && line !== lines[0])
        expect((await p.describe({ can: area })).length).toBeLessThanOrEqual(AreaLimits.one);
    }
  }, 60_000);

  it('one command with its arguments, one word, a search, the nearest name', async () => {
    const p = (plugin = await createStructPlugin(DefaultStructPluginSpec()));
    const set = await p.describe({ can: 'canvas.set' });
    expect(set).toMatch(/^canvas\.set \{ /);
    const load = await p.describe({ can: 'data.load-entry' });
    expect(load).toMatch(/^data\.load-entry \{ .*id/);
    expect(load.split('\n').length).toBeGreaterThan(2);
    expect(await p.describe({ can: 'behaviors' })).toContain('behavior');
    expect(await p.describe({ can: 'history.limit' })).toMatch(/^history\.limit: default \d+/);
    expect(await p.describe({ can: 'focus.sett' })).toMatch(/did you mean focus\.set\?/);
  }, 60_000);

  it('what is not here, with the line that brings it', async () => {
    const p = (plugin = await createStructPlugin(MinimalStructPluginSpec()));
    const text = await p.describe({ can: 'measurement.add-distance' });
    expect(text).toMatch(/^Nothing here is called "measurement\.add-distance".*\n.*import \{ Measurement \} from/);
    expect(await p.describe({ can: 'not here' })).toContain('Measurement: a feature: import { Measurement }');
  }, 60_000);

  it('found by the words people have for it, a wish of two as well; a question of any length at once', async () => {
    const p = (plugin = await createStructPlugin(DefaultStructPluginSpec()));
    const found: Record<string, string> = {
      'ligand color': 'representation.color',
      surfaces: 'molecular-surface',
      sticks: 'ball-and-stick',
      colour: 'representation.color',
      resi: 'residue numbers',
      screenshot: 'export.image',
    };
    for (const [asked, what] of Object.entries(found)) expect(await p.describe({ can: asked })).toContain(what);
    const long = 'x'.repeat(1_000_000);
    expect((await p.describe({ can: long })).length).toBeLessThan(AreaLimits.one);
  }, 60_000);

  it('a representation and a theme by name alone: the command that takes it', async () => {
    const p = (plugin = await createStructPlugin(DefaultStructPluginSpec()));
    const cartoon = await p.describe({ can: 'cartoon' });
    expect(cartoon).toMatch(/^ {2}Given to representation\.set: \{ type: 'cartoon' \}$/m);
    expect(await p.describe({ can: 'chain-id' })).toContain("Given to representation.color-by: { theme: 'chain-id' }");
    // (those that load on first use are there too, and the way to run is said of all)
    expect(await p.describe({ can: 'molecular-surface' })).toMatch(/^molecular-surface\n {2}\(representations/);
    const all = await p.describe({ can: true });
    expect(all).toContain('answers { ok, message, value } and never throws');
    expect(all).toContain("named by '1CBS', '#1' or its ref");
  }, 60_000);

  it('why not now, what is required, what is off, and what a language has no word for', async () => {
    const p = (plugin = await createStructPlugin(DefaultStructPluginSpec()));
    expect(await p.describe({ can: 'representation.color' })).toMatch(/^ {2}Not now: Nothing is loaded/m);
    expect(await p.describe({ can: 'data.load-entry' })).toMatch(/ids: .*required/);
    // (what a target is, PyMOL's words where they are read)
    expect(await p.describe({ can: 'focus.set' })).toMatch(/^ {2}target: 'ligand', .*#1: ligand.*byres/m);
    const off = p.behaviors.list().find((b) => !b.enabled)!;
    expect(await p.describe({ can: off.id })).toContain('(off)');
    // (PyMOL's own, and reads nothing here)
    expect(await p.describe({ can: 'numeric_type' })).toMatch(/^Nothing/);
  }, 60_000);

  it('a command of a part that loads on first use: loaded as it is asked for, with what it takes', async () => {
    const paint = {
      id: 'wall.paint',
      title: 'Paint',
      category: 'Wall',
      effect: 'navigate',
      params: () => ({ coats: PD.Numeric(2, { min: 1, max: 3, step: 1 }) }),
      run: async () => undefined,
    };
    const later = {
      id: 'wall',
      title: 'Wall',
      stub: { commands: [{ id: 'wall.paint', title: 'Paint', category: 'Wall' }] },
      load: async () => ({ id: 'wall', title: 'Wall', commands: () => [paint] }),
    };
    const spec = MinimalStructPluginSpec();
    const p = (plugin = await createStructPlugin({ ...spec, extensions: [later] } as never));
    expect(await p.describe({ can: 'wall.paint' })).toMatch(/^ {2}coats.*1 to 3/m);
  }, 60_000);

  it('here without a part of it: that part; a format or a theme of an extension: what brings it', async () => {
    const p = (plugin = await createStructPlugin(DefaultStructPluginSpec()));
    const none = await p.describe({ can: 'not here' });
    expect(none).not.toMatch(/^ {2}Measurement: /m);
    const scene = await createStructPlugin(ScenePluginSpec());
    expect(await scene.describe({ can: 'not here' })).toMatch(/^ {2}Measurement: .*then features: \[Measurement\]/m);
    expect(await scene.describe({ can: 'cube' })).toContain('Volume');
    expect(await scene.describe({ can: 'plddt-confidence' })).toMatch(/^Nothing[^]*import /);
    expect(await p.describe({ can: 'molecular-surface' })).toContain("type: 'molecular-surface'");
    expect(await p.describe({ can: 'residue-name' })).toContain("theme: 'residue-name'");
    expect(await scene.describe({ can: 'residue-name' })).toContain("theme: 'residue-name'");
    await scene.dispose();
  }, 60_000);

  it('a word that was added, once and as it was added', async () => {
    const p = (plugin = await createStructPlugin(DefaultStructPluginSpec()));
    await p.targets.addWords('page', [{ name: 'pocket', about: 'Holds the ligand', select: 'resi 45' }]);
    const text = await p.describe({ can: 'pocket' });
    expect(text.match(/Holds the ligand/g)).toHaveLength(1);
    expect((await p.describe({ can: true })).match(/\bpocket\b/g)).toHaveLength(1);
  }, 60_000);

  it('a failure of its own is a sentence, never thrown', async () => {
    const p = (plugin = await createStructPlugin(MinimalStructPluginSpec()));
    vi.spyOn(p.commands, 'catalogue').mockImplementation(() => {
      throw new Error('broken');
    });
    expect(await p.describe({ can: true })).toBe('Not described: broken');
  }, 60_000);

  it('never a text that the host gave: neither its settings nor an address in a reason', async () => {
    const spec = MinimalStructPluginSpec();
    plugin = await createStructPlugin({
      ...spec,
      config: {
        ...spec.config,
        history: { ...spec.config?.history, limit: 4321 },
        mine: { key: 'hush-hush' },
      } as never,
    });
    const text = await plugin.describe({ can: 'config' });
    expect(text).toContain('history.limit: default');
    expect(text).not.toMatch(/4321|hush/);
    const [first, ...rest] = plugin.commands.catalogue();
    const told = { ...first, reason: 'Nothing at https://user:hush@example.org/x?token=hush' };
    vi.spyOn(plugin.commands, 'catalogue').mockReturnValue([told, ...rest]);
    const one = await plugin.describe({ can: first.id });
    expect(one).toContain('Not now: Nothing at');
    expect(one).not.toContain('hush');
  }, 60_000);

  it('never an address or a header that the host gave', async () => {
    const url = 'https://user:secret@files.example.org/data?token=secret';
    const spec = MinimalStructPluginSpec();
    const entries = { mine: { label: 'Mine', url: () => url } };
    plugin = await createStructPlugin({ ...spec, config: { ...spec.config, data: { entries } as never } });
    for (const can of [true, 'settings', 'sources', 'data.entries', 'data.load-entry'])
      expect(await plugin.describe({ can })).not.toMatch(/secret|token/);
  }, 60_000);
});
