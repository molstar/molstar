/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { MinimalStructPluginSpec } from '@molstar/struct-plugin/spec-minimal';
import { hemeCif, recordingAssets, testStructPlugin } from '@molstar/struct-plugin/testing';
import { Zip } from '@molstar/core/util/zip/zip';
import { afterEach, describe, expect, it } from 'vitest';
import { recordIdOf, Zenodo, ZenodoCommandIds, type ZenodoListing } from '../struct-plugin.js';
import { importParams, loadArgsOf, ZenodoSectionModel } from '../struct/section-model.js';
import { ZenodoViews } from '../struct-viewer.js';

// Zenodo's Struct* part (the package's `_spec`): a record listed from a recorded answer in Zenodo's shape (never the
// network), each file said readable by the plugin's formats, one loaded through the plugin's own load in one step;
// Home's section's model (v5's `ZenodoImportUI`) over the same commands.

const Api = 'https://zenodo.org/api/records/1234567';
const file = (key: string, size: number) => ({
  key,
  size,
  type: key.slice(key.lastIndexOf('.') + 1),
  links: { self: `${Api}/files/${key}/content` },
});
const Record = {
  id: 1234567,
  metadata: { title: 'A <b>simulation</b> of 1TQN' },
  files: [file('model.cif', 4096), file('traj.xtc', 1 << 20), file('notes.txt', 12), file('all.zip', 2048)],
};

/** 1TQN's eight fixture atoms over two frames, LAMMPS's text dump (a coordinates format of the plugin). */
const lammps = () =>
  [0, 1]
    .map((t) =>
      [
        'ITEM: TIMESTEP',
        `${t}`,
        'ITEM: NUMBER OF ATOMS',
        '8',
        'ITEM: BOX BOUNDS pp pp pp',
        '0 20',
        '0 20',
        '0 20',
        'ITEM: ATOMS id type x y z',
        ...Array.from({ length: 8 }, (_, i) => `${i + 1} 1 ${i * 1.5 + t} 0.0 0.0`),
      ].join('\n'),
    )
    .join('\n');
/** A Gaussian cube of 2×2×2 values (a volume format of the plugin, text). */
const cube = () =>
  [
    'cube',
    'test',
    '1 0.0 0.0 0.0',
    '2 1.0 0.0 0.0',
    '2 0.0 1.0 0.0',
    '2 0.0 0.0 1.0',
    '1 0.0 0.0 0.0 0.0',
    '0.1 0.2 0.3 0.4',
    '0.5 0.6 0.7 0.8',
    '',
  ].join('\n');
/** A ZIP of one mmCIF, made once. */
let zipBytes: Uint8Array | undefined;
const zipped = () => zipBytes;

const served = () =>
  recordingAssets((url) => {
    if (url === Api) return JSON.stringify(Record);
    if (url === `${Api}/files/model.cif/content`) return hemeCif();
    if (url === `${Api}/files/traj.lammpstrj/content`) return lammps();
    if (url === `${Api}/files/map.cube/content`) return cube();
    if (url === `${Api}/files/all.zip/content`) return zipped();
    return undefined;
  });

let plugin: StructPlugin | undefined;
afterEach(async () => {
  await plugin?.dispose();
  plugin = undefined;
});

type Outcome = { ok: boolean; message?: string; value?: unknown };
const run = (p: StructPlugin, id: string, args: object) =>
  p.commands.run(id as never, args as never, { origin: 'person' } as never) as Promise<Outcome>;

async function setup(assets = served()) {
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [Zenodo],
    assets,
    config: { security: { host: 'app' } as never },
  });
  return { p: plugin, assets };
}

describe('Zenodo (Struct*)', () => {
  it('fills Home’s import section (its view a chunk), the plugin part’s commands lazy', async () => {
    expect(ZenodoViews.stub.places).toEqual([
      expect.objectContaining({ place: 'home-import', id: 'zenodo.home', label: 'Zenodo Import' }),
    ]);
    const { p } = await setup();
    expect(p.extensions.list.value.find((e) => e.id === 'zenodo')?.state).toBe('stub');
    expect(p.commands.get(ZenodoCommandIds.list)).toBeDefined();
    expect(p.commands.get(ZenodoCommandIds.load)).toBeDefined();
  });

  it('without the data loads it says so, never every file unreadable', async () => {
    const core = MinimalStructPluginSpec().features.filter((f) => f.id !== 'data-loads');
    plugin = await testStructPlugin({ features: core, replace: true, extensions: [Zenodo], assets: served() });
    const r = await run(plugin, ZenodoCommandIds.list, { record: '1234567' });
    expect(r.ok).toBe(false);
    expect(r.message).toMatch(/compose the data loads feature/);
  });

  it('reads a record id from an id, a DOI or a link', () => {
    expect(recordIdOf(' 1234567 ')).toBe('1234567');
    expect(recordIdOf('10.5281/zenodo.1234567')).toBe('1234567');
    expect(recordIdOf('https://zenodo.org/records/1234567')).toBe('1234567');
    expect(recordIdOf('https://zenodo.org/record/1234567?x=1')).toBe('1234567');
    expect(recordIdOf('1tqn')).toBeUndefined();
  });

  it('lists a record (a read): each file what it can be loaded as, by the plugin’s formats', async () => {
    const { p, assets } = await setup();
    const r = await run(p, ZenodoCommandIds.list, { record: '10.5281/zenodo.1234567' });
    expect(r.ok, r.message).toBe(true);
    expect(assets.reads).toEqual([Api]);
    const listing = r.value as ZenodoListing;
    expect(listing.title).toBe('A <b>simulation</b> of 1TQN');
    const by = Object.fromEntries(listing.files.map((f) => [f.name, [f.kinds, f.format]]));
    expect(by).toEqual({
      'model.cif': [['structure', 'topology'], 'mmcif'],
      'traj.xtc': [['coordinates'], 'xtc'],
      'notes.txt': [[], undefined],
      'all.zip': [['compressed'], 'zip'],
    });
    expect(r.message).toMatch(/4 files, 3 readable/);
  });

  it('a record Zenodo does not have, or text that is not one: said, nothing loaded', async () => {
    const { p, assets } = await setup(recordingAssets(() => undefined));
    const missing = await run(p, ZenodoCommandIds.list, { record: '999' });
    expect(missing.ok).toBe(false);
    expect(missing.message).toMatch(/Zenodo record 999/);
    const bad = await run(p, ZenodoCommandIds.list, { record: 'not a record' });
    expect(bad.ok).toBe(false);
    expect(bad.message).toMatch(/is not a Zenodo record/);
    expect(assets.reads).toEqual(['https://zenodo.org/api/records/999']);
    expect(p.models.scene.roots.value).toHaveLength(0);
  });

  it('Home’s section: Load Record, v5’s import form, Import File loads the structure in one step', async () => {
    const { p, assets } = await setup();
    const model = new ZenodoSectionModel((id, args) =>
      p.commands.run(id as never, args as never, { origin: 'person' } as never),
    );
    model.record.setAt('record', '1234567');
    expect((await model.list()).ok).toBe(true);
    expect(model.listing.value?.id).toBe('1234567');
    const form = model.importForm.value!;
    // v5's types: a structure first, a trajectory (topology and coordinates), an archive; the text file in none
    expect((form.params.type as any).select.options.map((o: string[]) => o[0])).toEqual([
      'structure',
      'trajectory',
      'compressed',
    ]);
    const type = form.values.value.type as { name: string; params: string };
    expect(type.name).toBe('structure');
    expect(loadArgsOf(type)).toEqual({
      kind: 'structure',
      url: `${Api}/files/model.cif/content`,
      format: 'mmcif',
      binary: false,
    });
    const steps = p.models.history.steps.value.length;
    const r = await model.load();
    expect(r?.ok, r?.message).toBe(true);
    await p.settle();
    expect(p.models.history.steps.value.length).toBe(steps + 1);
    expect(p.models.scene.roots.value.filter((n) => n.kind === 'structure')).toHaveLength(1);
    expect(assets.reads).toContain(`${Api}/files/model.cif/content`);
    model.clear();
    expect(model.listing.value).toBeUndefined();
    expect(model.importForm.value).toBeUndefined();
  });

  it('each kind loads through its own load, one step each: a trajectory, a volume, an archive', async () => {
    zipBytes = new Uint8Array(
      (await Zip(
        { 'inner.cif': new TextEncoder().encode(hemeCif()) as Uint8Array<ArrayBuffer> },
        true,
      ).run()) as ArrayBuffer,
    );
    const { p } = await setup();
    const at = (name: string) => `${Api}/files/${name}/content`;
    const steps = () => p.models.history.steps.value.length;
    const cases: [string, object][] = [
      [
        'trajectory',
        {
          kind: 'trajectory',
          topology: { url: at('model.cif'), format: 'mmcif', binary: false },
          coordinates: { url: at('traj.lammpstrj'), format: 'lammpstrj' },
        },
      ],
      ['volume', { kind: 'volume', url: at('map.cube'), format: 'cube', binary: false }],
      ['compressed', { kind: 'compressed', url: at('all.zip'), format: 'zip', binary: true }],
    ];
    for (const [kind, args] of cases) {
      const before = steps();
      const r = await run(p, ZenodoCommandIds.load, args);
      expect(r.ok, `${kind}: ${r.message}`).toBe(true);
      await p.settle();
      expect(steps(), kind).toBe(before + 1);
    }
    const kinds = p.models.scene.roots.value.map((n) => n.kind);
    expect(kinds.filter((k) => k === 'structure').length).toBeGreaterThanOrEqual(2);
    expect(kinds).toContain('volume');
  });

  it('v5’s import types from the files: trajectory only with coordinates, none when nothing is readable', () => {
    const f = (name: string, kinds: string[], format?: string) =>
      ({ name, size: 1, url: `u/${name}`, kinds, format, binary: false }) as never;
    const both = importParams([f('a.pdb', ['structure', 'topology'], 'pdb'), f('b.dcd', ['coordinates'], 'dcd')]);
    const names = (both.type as any).select.options.map((o: any) => o[0]);
    expect(names).toEqual(['structure', 'trajectory']);
    expect(
      loadArgsOf({ name: 'trajectory', params: { topology: 'u/a.pdb|pdb|false', coordinates: 'u/b.dcd|dcd|true' } }),
    ).toEqual({
      kind: 'trajectory',
      topology: { url: 'u/a.pdb', format: 'pdb', binary: false },
      coordinates: { url: 'u/b.dcd', format: 'dcd' },
    });
    const none = importParams([f('n.txt', [])]);
    expect(none.type.defaultValue.name).toBe('');
  });
});
