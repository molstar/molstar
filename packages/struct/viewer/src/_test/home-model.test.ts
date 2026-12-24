/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { HomeModel } from '../views/home/home-model.js';
import { BuiltInWells } from '../views/home/home-forms.js';

// Home's model (viewer › Home), headless: no DOM, a real plugin over fixtures. F-HOME-1 (the session line, Clear),
// F-LOAD-9 (the wells from the registry), F-LOAD-1 and EC-50 (a copy), EC-51 (a failure keeps the form), F-HOME-3.

// PDBe's servers as configured, its default variant read from the fixtures
const Entries = {
  data: {
    entries: {
      pdb: {
        servers: {
          pdbe: {
            choice: {
              default: 'updated',
              files: { updated: { url: 'fixture:{id_lower}_updated.cif', binary: false } },
            },
          },
        },
      },
    },
  },
};
const IdPath = 'source:pdb/provider/id';
const idOf = (m: HomeModel) =>
  (m.wells.value[0].form!.values.value.source as { params: { provider: { id: string } } }).params.provider.id;

let plugin: StructPlugin;
const own = {
  id: 'zenodo',
  title: 'Zenodo',
  loadActions: [{ command: 'zenodo.list', title: 'Zenodo', description: 'Files of a record', order: 100 }],
  commands: () => [
    {
      id: 'zenodo.list',
      title: 'List Zenodo files',
      category: 'Data',
      effect: 'view' as const,
      params: () => ({ record: PD.Text('', { label: 'Record' }) }),
      run: async () => ({ changed: false }),
    },
  ],
};
beforeAll(async () => {
  plugin = await testStructPlugin({
    features: [...DefaultStructPluginSpec().features, own],
    replace: true,
    fixtures: ['1cbs_updated.cif', '1grm_updated.cif'],
    config: Entries,
  });
});
afterAll(async () => {
  await plugin?.dispose();
});

let model: HomeModel | undefined;
let scenes = 0;
let shown = true;
afterEach(async () => {
  model?.dispose();
  model = undefined;
  await plugin.commands.run('session.clear', { confirm: true });
  await plugin.settle();
});
const home = () => {
  scenes = 0;
  shown = true;
  return (model = new HomeModel({ plugin, shows: () => shown, openScene: () => void scenes++ }));
};
const ids = (m: HomeModel, text: string) => {
  const well = m.wells.value[0];
  well.form!.setAt(IdPath, text);
  return well;
};

describe('the session line (F-HOME-1)', () => {
  it('none while nothing is loaded; "1CBS · N atoms" with one entry; the sum with several', async () => {
    const m = home();
    // Home reads the plugin's session summary (plugin › Session, Summary), never a derivation of its own
    expect(m.session).toBe(plugin.models.session.summary);
    expect(m.session.value).toBeUndefined();
    await ids(m, '1cbs').run();
    await plugin.settle();
    // a subscriber gets the current value at once, as a state's
    const seen: unknown[] = [];
    plugin.models.session.summary.subscribe((v) => seen.push(v)).unsubscribe();
    expect(seen).toEqual([expect.objectContaining({ title: '1CBS' })]);
    expect(m.session.value).toMatchObject({
      title: '1CBS',
      structures: 1,
      volumes: 0,
      others: 0,
      text: expect.stringMatching(/^1CBS · [\d,]+ atoms$/),
    });
    // the counted atoms of the structure (the design's "3,624" was the mock's fake)
    const facts = plugin.models.scene.facts(plugin.models.scene.roots.value[0].id).value;
    expect(facts).not.toBe('pending');
    expect(m.session.value!.text).toBe(`1CBS · ${(facts as { atoms: number }).atoms.toLocaleString('en-US')} atoms`);
    expect(m.session.value!.text).toBe('1CBS · 1,213 atoms');
    await ids(m, '1grm').run();
    await plugin.settle();
    expect(m.session.value!.structures).toBe(2);
    expect(m.session.value!.text).toMatch(/^2 structures · [\d,]+ atoms$/);
  });

  it('Clear removes everything with no confirm, one step Undo brings back; the line goes', async () => {
    const m = home();
    await ids(m, '1cbs').run();
    await plugin.settle();
    expect(m.session.value).toBeDefined();
    const steps = plugin.models.history.steps.value.length;
    const r = await m.clear();
    expect(r.ok).toBe(true);
    await plugin.settle();
    expect(m.session.value).toBeUndefined();
    expect(plugin.models.history.steps.value).toHaveLength(steps + 1);
    await plugin.commands.run('history.undo', {});
    await plugin.settle();
    expect(m.session.value?.structures).toBe(1);
  });
});

describe('the wells (F-LOAD-9)', () => {
  it('are the registry as composed, in its order: the built-ins, then the extension’s; the first opens', () => {
    const m = home();
    const titles = m.wells.value.map((w) => w.action.title);
    expect(titles).toEqual([
      'Download structure',
      'Open files',
      'Download density',
      'Download file',
      'Load trajectory',
      'Download data',
      'Paste data',
      'Zenodo',
    ]);
    expect(m.wells.value.map((w) => w.open)).toEqual([true, false, false, false, false, false, false, false]);
    expect(titles).toEqual(plugin.models.loadActions.value.map((a) => a.title));
  });

  it('MolViewSpec and SeqViewSpec are formats the file wells read, not wells of their own', () => {
    const m = home();
    expect(m.wells.value.map((w) => w.action.command)).not.toContain('data.load-mvs');
    expect(m.wells.value.map((w) => w.action.command)).not.toContain('data.load-svs');
    expect(m.formats()).toMatch(/MolViewSpec: .*\.mvsj/);
  });

  it('a form is the well’s params: groups of their own (never a sub-fold), the sources the plugin reads', () => {
    const m = home();
    const entry = m.wells.value[0].form!;
    // v5's shape: the source mapped to its group, the id the provider's pivot, the server mapped to its variant
    expect(Object.keys(entry.params)).toEqual(['source']);
    const source = entry.params.source as PD.Mapped<any>;
    expect(source.select.options.map((o) => o[0])).toEqual(Object.keys(plugin.config.data.entries));
    const pdb = source.map('pdb') as PD.Group<any>;
    expect(Object.keys(pdb.params)).toEqual(['provider', 'options']);
    expect(pdb.params.provider).toMatchObject({ type: 'group', pivot: 'id' });
    expect(pdb.params.options.type).toBe('group');
    expect(pdb.params.options.isExpanded).toBeFalsy();
    // an extension’s well takes its command’s own params
    expect(Object.keys(m.wells.value.at(-1)!.form!.params)).toEqual(['record']);
  });

  it('a well made again only when what its form lists changes, keeping what was typed', () => {
    const m = home();
    const before = m.wells.value;
    ids(m, '1cbs');
    // the registry says the same again: the same wells, the same forms
    plugin.models.loadActions.value;
    expect(m.wells.value).toBe(before);
    expect(idOf(m)).toBe('1cbs');
  });
});

describe('a load from a well (F-LOAD-1)', () => {
  it('runs the command as the person’s, the well busy while it runs, one step', async () => {
    const m = home();
    const well = ids(m, '1cbs 1grm');
    const steps = plugin.models.history.steps.value.length;
    const run = well.run();
    expect(well.busy.value).toBe(true);
    expect(m.busy.value).toBe(true);
    const r = await run;
    expect(r?.ok).toBe(true);
    expect(well.busy.value).toBe(false);
    expect(m.busy.value).toBe(false);
    expect(plugin.models.history.steps.value).toHaveLength(steps + 1);
    expect(plugin.models.scene.roots.value.filter((n) => n.kind === 'structure')).toHaveLength(2);
  });

  it('an entry loaded already loads nothing and says so, with its skipped entry; a copy loads it (EC-50)', async () => {
    const m = home();
    const well = ids(m, '1cbs');
    await well.run();
    const steps = plugin.models.history.steps.value.length;
    const again = await well.run();
    expect(again).toMatchObject({ ok: true, value: { skipped: [{ what: '1cbs', reason: 'loaded already' }] } });
    expect(plugin.models.history.steps.value).toHaveLength(steps);
    const copy = await (
      plugin.commands as unknown as { run(id: string, a: object, o: object): Promise<{ ok: boolean }> }
    ).run('data.load-entry', { ids: '1cbs', source: 'pdb', copy: true }, { origin: 'person' });
    expect(copy.ok).toBe(true);
    expect(plugin.models.scene.roots.value.filter((n) => n.kind === 'structure')).toHaveLength(2);
  });

  it('a check on what is typed stays at the field and runs nothing; typing again clears it (B9)', async () => {
    const m = home();
    const well = m.wells.value[0];
    const steps = plugin.models.history.steps.value.length;
    // the field holds v5's example id: emptied first
    well.form!.setAt(IdPath, '');
    expect(await well.run()).toBeUndefined();
    expect(well.form!.errors.value[IdPath]).toMatch(/Enter an entry id/);
    expect(well.busy.value).toBe(false);
    expect(plugin.models.history.steps.value).toHaveLength(steps);
    well.form!.setAt(IdPath, '1c');
    expect(well.form!.errors.value).toEqual({});
  });

  it('a failed load keeps the form’s values and the well’s params (EC-51), nothing half-built', async () => {
    const m = home();
    const well = ids(m, '9xyz');
    well.form!.setAt('source:pdb/options/assembly', '2');
    const r = await well.run();
    expect(r?.ok).toBe(false);
    expect(idOf(m)).toBe('9xyz');
    expect(well.form!.valueOf('source:pdb/options/assembly').value).toBe('2');
    // said at the id field too: which id, and why; typing clears it
    expect(well.form!.errors.value[IdPath]).toBe(r?.ok === false ? r.message : '');
    expect(well.form!.errors.value[IdPath]).toMatch(/9xyz.*: .*9xyz_updated\.cif/);
    well.form!.setAt(IdPath, '9xy');
    expect(well.form!.errors.value).toEqual({});
    // so does a load that made something (the status line's Retry)
    well.form!.setAt(IdPath, '9xyz');
    await well.run();
    expect(well.form!.errors.value[IdPath]).toBeDefined();
    await plugin.commands.run('data.load-entry', { ids: '1grm' }, { origin: 'person' });
    expect(well.form!.errors.value).toEqual({});
    await plugin.commands.run('session.clear', { confirm: true });
    expect(plugin.models.scene.roots.value).toHaveLength(0);
    expect(m.busy.value).toBe(false);
  });

  it('the arguments are the form’s: the source, the ids, the provider, the assembly and a preset only when chosen', () => {
    const m = home();
    const spec = BuiltInWells['data.load-entry'];
    const form = m.wells.value[0].form!;
    form.setAt(IdPath, ' 1cbs ');
    form.setAt('source:pdb/options/assembly', '1');
    // the server's choice is the form's (its default here: the fixtures'), the options only when changed
    expect(spec.args(form.values.value as Record<string, any>, plugin)).toEqual({
      ids: '1cbs',
      source: 'pdb',
      provider: 'pdbe',
      variant: 'updated',
      assembly: '1',
    });
    form.setAt('source:pdb/options/representation', 'cartoon');
    form.setAt('source:pdb/provider/server', { name: 'rcsb', params: { encoding: 'cif' } });
    expect(spec.args(form.values.value as Record<string, any>, plugin)).toMatchObject({
      provider: 'rcsb',
      encoding: 'cif',
      preset: 'cartoon',
    });
  });
});

describe('Scene after a person’s load (F-HOME-3)', () => {
  it('opens while Home shows, for a person’s load that made something', async () => {
    const m = home();
    await ids(m, '1cbs').run();
    await plugin.settle();
    expect(scenes).toBe(1);
    expect(m.session.value).toBeDefined();
  });

  it('not for a no-op load, another origin, or when the person went elsewhere', async () => {
    const m = home();
    const well = ids(m, '1cbs');
    shown = false;
    await well.run();
    await plugin.settle();
    expect(scenes).toBe(0);
    shown = true;
    await well.run(); // loaded already: nothing made
    await plugin.settle();
    expect(scenes).toBe(0);
    await plugin.api.data.loadEntry({ ids: '1grm' }, { origin: 'host' });
    await plugin.settle();
    expect(scenes).toBe(0);
    await plugin.api.data.loadEntry({ ids: '1grm', copy: true }, { origin: 'url' });
    await plugin.settle();
    expect(scenes).toBe(0);
  });
});

describe('what the person opened or folded', () => {
  it('stays when a well is made again (a format registered), and every well has its own id', async () => {
    const m = home();
    m.wells.value[0].setOpen(false);
    m.wells.value[2].setOpen(true);
    const before = m.wells.value.map((w) => w.id);
    expect(new Set(before).size).toBe(before.length);
    const remove = await plugin.extensions.mount({
      id: 'zzz',
      title: 'ZZZ',
      formats: [{ id: 'zzz', label: 'ZZZ', category: 'structure', extensions: ['zzz'], binary: false }],
    });
    try {
      // the files well lists formats: it is made again, its id with it
      expect(m.wells.value[1].id).not.toBe(before[1]);
      expect(m.wells.value.map((w) => w.open)).toEqual([false, false, true, false, false, false, false, false]);
    } finally {
      await remove();
    }
  });

  it('two actions of one command and title get ids of their own', async () => {
    const twin = await testStructPlugin({
      features: [
        ...DefaultStructPluginSpec().features,
        {
          id: 'twins',
          title: 'Twins',
          loadActions: [
            { command: 'data.load-url', title: 'Same', description: 'a', order: 100 },
            { command: 'data.load-url', title: 'Same', description: 'b', order: 101 },
          ],
        },
      ],
      replace: true,
    });
    const t = new HomeModel({ plugin: twin, shows: () => true, openScene: () => {} });
    const same = t.wells.value.filter((w) => w.action.title === 'Same');
    expect(same).toHaveLength(2);
    expect(same[0].id).not.toBe(same[1].id);
    t.dispose();
    await twin.dispose();
  });
});
