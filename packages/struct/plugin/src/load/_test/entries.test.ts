/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { VolumeConfigDefaults } from '../../features/volume/config.js';
import type { StructPlugin } from '../../plugin.js';
import { testStructPlugin } from '../../testing.js';
import { DefaultStructPluginSpec } from '../../spec-default.js';
import { DataConfigDefaults } from '../config.js';
import { entryOf } from '../entry-ids.js';
import { entryLocation, entryUrl } from '../entries.js';
import type { LoadResult } from '../types.js';

const entries = DataConfigDefaults().data.entries;
const at = (source: string, id: string, args: object = {}, fallback = 'pdbe') =>
  entryLocation(entries[source], id, args, fallback);

// Every URL below is the one v5's `DownloadStructure` builds (`packages/engine/core/src/state/actions/structure.ts`).
describe("data.load-entry builds v5's URLs, offline", () => {
  it('PDB at PDBe: Updated (bcif) by default, Updated, Archival', () => {
    expect(at('pdb', '1TQN')).toMatchObject({
      id: '1TQN',
      url: 'https://www.ebi.ac.uk/pdbe/entry-files/download/1tqn.bcif',
      binary: true,
    });
    expect(at('pdb', '1TQN', { variant: 'updated' })).toMatchObject({
      url: 'https://www.ebi.ac.uk/pdbe/static/entry/1tqn_updated.cif',
      binary: false,
    });
    expect(at('pdb', '1TQN', { variant: 'archival' })).toMatchObject({
      url: 'https://www.ebi.ac.uk/pdbe/static/entry/1tqn.cif',
      binary: false,
    });
  });

  it('PDB at RCSB PDB: bcif by default, cif', () => {
    expect(at('pdb', '1tqn', { provider: 'rcsb' })).toMatchObject({
      url: 'https://models.rcsb.org/1TQN.bcif',
      binary: true,
    });
    expect(at('pdb', '1tqn', { provider: 'rcsb', encoding: 'cif' })).toMatchObject({
      url: 'https://files.rcsb.org/download/1TQN.cif',
      binary: false,
    });
    // the default server is `config.data.providers.pdb`
    expect(at('pdb', '1tqn', {}, 'rcsb')?.url).toBe('https://models.rcsb.org/1TQN.bcif');
  });

  it('PDB at PDBj: the divided folder of the id', () => {
    expect(at('pdb', '1TQN', { provider: 'pdbj' })).toMatchObject({
      url: 'https://data.pdbjlc1.pdbj.org/pub/pdb/data/structures/divided/mmCIF/tq/1tqn.cif',
      binary: false,
    });
  });

  it('an extended PDB id: `pdb_0000…` by its last four at every server, a later one as written; the label as written', () => {
    const urls = (id: string) =>
      [{}, { variant: 'updated' }, { variant: 'archival' }, { provider: 'rcsb' }, { provider: 'pdbj' }].map(
        (args) => at('pdb', id, args)?.url,
      );
    expect(urls('pdb_00001tqn')).toEqual(urls('1tqn'));
    expect(at('pdb', 'PDB_00001TQN')?.label).toBe('PDBe: PDB_00001TQN (updated cif)');
    expect(at('pdb', 'pdb_1000axyz')?.url).toBe('https://www.ebi.ac.uk/pdbe/entry-files/download/pdb_1000axyz.bcif');
    expect(at('pdb', 'pdb_1000axyz', { provider: 'pdbj' })?.url).toBe(
      'https://data.pdbjlc1.pdbj.org/pub/pdb/data/structures/divided/mmCIF/xy/pdb_1000axyz.cif',
    );
    expect(entryUrl('x/{id_hash}', 'pdb_00001TQN')).toBe('x/tq');
    expect(at('pdb-ihm', 'pdb_00008ZZC')).toMatchObject({
      url: 'https://pdb-ihm.org/bcif/8zzc.bcif',
      label: 'PDB-IHM: PDB_00008ZZC',
    });
    expect(at('pdb-ihm', 'pdb_1000axyz')?.url).toBe('https://pdb-ihm.org/bcif/pdb_1000axyz.bcif');
  });

  it('PDB-IHM: bcif by default, cif; a PDB id as is, a PDB-IHM id padded to PDBDEV_', () => {
    expect(at('pdb-ihm', '8ZZC')).toMatchObject({ url: 'https://pdb-ihm.org/bcif/8zzc.bcif', binary: true });
    expect(at('pdb-ihm', '8zzc', { encoding: 'cif' })).toMatchObject({
      url: 'https://pdb-ihm.org/cif/8zzc.cif',
      binary: false,
    });
    expect(at('pdb-ihm', '00000012', { encoding: 'cif' })?.url).toBe('https://pdb-ihm.org/cif/PDBDEV_00000012.cif');
    expect(at('pdb-ihm', 'pdbdev_00000012')?.url).toBe('https://pdb-ihm.org/bcif/PDBDEV_00000012.bcif');
  });

  it('SWISS-MODEL: the UniProt accession, upper case, a PDB file', () => {
    expect(at('swissmodel', 'q9y2i8')).toMatchObject({
      id: 'q9y2i8',
      url: 'https://swissmodel.expasy.org/repository/uniprot/Q9Y2I8.pdb',
      binary: false,
    });
    expect(entries.swissmodel.format).toBe('pdb');
  });

  it('AlphaFold DB: the prediction API read first, its bcifUrl or cifUrl; a version suffix dropped', () => {
    expect(at('afdb', 'Q8W3K0')).toMatchObject({
      id: 'Q8W3K0',
      url: 'https://www.alphafold.ebi.ac.uk/api/prediction/Q8W3K0',
      binary: true,
      index: 'bcifUrl',
    });
    expect(at('afdb', 'af-q14676-4-f1-v6', { encoding: 'cif' })).toMatchObject({
      url: 'https://www.alphafold.ebi.ac.uk/api/prediction/AF-Q14676-4-F1',
      binary: false,
      index: 'cifUrl',
    });
  });

  it.each([
    ['AF-P04637-F1', 'AF-P04637-F1'],
    ['P04637', 'P04637'],
    ['P04637-2', 'P04637-2'],
    ['AF-P04637-F1-v4', 'AF-P04637-F1'],
    ['AF-0000000066074510', 'AF-0000000066074510'],
  ])('AlphaFold DB: %s asks for %s', (id, asked) => {
    expect(at('afdb', id)).toMatchObject({
      url: `https://www.alphafold.ebi.ac.uk/api/prediction/${asked}`,
      label: `AlphaFold DB: ${id}`,
    });
  });

  it('Model Archive: lower case, without `www.`', () => {
    expect(at('model-archive', 'MA-BAK-CEPC-0003')?.url).toBe(
      'https://modelarchive.org/doi/10.5452/ma-bak-cepc-0003.cif',
    );
  });

  it('PubChem: the 3D conformer as SDF, read as MOL', () => {
    expect(at('pubchem', '2244')?.url).toBe(
      'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/CID/2244/record/SDF/?record_type=3d',
    );
    expect(entries.pubchem.format).toBe('mol');
  });

  it("each source's example id, id label and description are v5's", () => {
    const ids = Object.fromEntries(Object.entries(entries).map(([k, e]) => [k, [e.id?.label, e.id?.example]]));
    expect(ids).toEqual({
      pdb: ['PDB Id(s)', '1tqn'],
      'pdb-ihm': ['PDB-IHM Id(s)', '8zzc'],
      swissmodel: ['UniProtKB AC(s)', 'Q9Y2I8'],
      afdb: ['ID(s)', 'Q8W3K0'],
      'model-archive': ['Accession Code(s)', 'ma-bak-cepc-0003'],
      pubchem: ['PubChem ID', '2244,2245'],
    });
  });

  it('a server or a variant the source lacks reads nothing; an id never changes the path', () => {
    expect(at('pdb', '1tqn', { provider: 'nowhere' })).toBeUndefined();
    expect(at('pdb', '1tqn', { variant: 'nowhere' })).toBeUndefined();
    expect(() => at('pdb', '../x')).toThrow();
  });
});

// v5's `DownloadDensity` (`packages/engine/core/src/state/actions/volume.ts`).
describe("data.load-volume builds v5's URLs, offline", () => {
  const sources = VolumeConfigDefaults().data.volume.sources;
  const vol = (source: string, id: string, args: object = {}, detail = 3) =>
    entryLocation(sources[source], id, args, 'pdbe', { detail })?.url;

  it('PDB X-ray maps: 2Fo-Fc by default, Fo-Fc', () => {
    expect(vol('pdb-xray', '1TQN')).toBe('https://www.ebi.ac.uk/pdbe/coordinates/files/1tqn.ccp4');
    expect(vol('pdb-xray', '1TQN', { type: 'fofc' })).toBe(
      'https://www.ebi.ac.uk/pdbe/coordinates/files/1tqn_diff.ccp4',
    );
  });

  it('an extended PDB id by its last four (PDBe’s density server knows no other)', () => {
    for (const source of ['pdb-xray', 'pdb-xray-ds']) expect(vol(source, 'pdb_00001tqn')).toBe(vol(source, '1tqn'));
  });

  it('the density servers, PDBe and RCSB PDB, with the detail', () => {
    expect(vol('pdb-xray-ds', '1TQN')).toBe('https://www.ebi.ac.uk/pdbe/densities/x-ray/1tqn/cell?detail=3');
    expect(vol('pdb-xray-ds', '1TQN', { provider: 'rcsb' }, 5)).toBe('https://maps.rcsb.org/x-ray/1tqn/cell?detail=5');
    expect(vol('pdb-emd-ds', 'EMD-8004')).toBe('https://www.ebi.ac.uk/pdbe/densities/emd/emd-8004/cell?detail=3');
    expect(vol('pdb-emd-ds', 'emd-8004', { provider: 'rcsb' })).toBe('https://maps.rcsb.org/em/emd-8004/cell?detail=3');
  });
});

describe('entryOf: the entry a text names by its form', () => {
  it.each([
    ['1cbs', 'pdb', '1cbs'],
    [' 1CBS ', 'pdb', '1cbs'],
    ['pdb_00001cbs', 'pdb', '1cbs'],
    ['pdb_1000axyz', 'pdb', 'pdb_1000axyz'],
    ['AF-P04637-F1', 'afdb', 'AF-P04637-F1'],
    ['af-p04637-2-f1-v4', 'afdb', 'AF-P04637-2-F1'],
    ['AF-A0A023GPI8-F1', 'afdb', 'AF-A0A023GPI8-F1'],
    ['AF-0000000066074510', 'afdb', 'AF-0000000066074510'],
    ['AF-P04637-F1-model_v4', 'afdb', 'AF-P04637-F1'],
    ['pdbdev_00000012', 'pdb-ihm', 'PDBDEV_00000012'],
  ])('%s', (text, source, id) => {
    expect(entryOf(text)).toEqual({ source, id });
  });

  it.each(['P04637', 'P04637-2', 'AF-P04637', 'emd-8004', '8004x', './1cbs', '1cbs.cif', 'https://x.org/1cbs', ''])(
    'not an entry: %s',
    (text) => {
      expect(entryOf(text)).toBeUndefined();
    },
  );
});

describe("data.load-entry's params are v5's", () => {
  let p: StructPlugin | undefined;
  afterEach(async () => {
    await p?.dispose();
    p = undefined;
  });

  const paramsOf = (q: StructPlugin, values: object) => {
    const def = q.commands.get('data.load-entry')!;
    return def.params!(q.commands.context.value, values as never);
  };

  it('they follow the source and the server: the example id, the server and its variant or encoding', async () => {
    p = await testStructPlugin();
    const pdb = paramsOf(p, {});
    expect(pdb.ids).toMatchObject({ defaultValue: '1tqn', label: 'PDB Id(s)' });
    expect(pdb.provider).toMatchObject({ defaultValue: 'pdbe' });
    expect((pdb.provider as { options: unknown[] }).options.map((o) => (o as string[])[0])).toEqual([
      'pdbe',
      'rcsb',
      'pdbj',
    ]);
    expect(pdb.variant).toMatchObject({ defaultValue: 'updated-bcif' });
    expect(pdb.encoding).toBeUndefined();
    const rcsb = paramsOf(p, { provider: 'rcsb' });
    expect(rcsb.encoding).toMatchObject({ defaultValue: 'bcif' });
    expect(rcsb.variant).toBeUndefined();
    expect(paramsOf(p, { source: 'swissmodel' }).ids).toMatchObject({ defaultValue: 'Q9Y2I8' });
    expect(paramsOf(p, { source: 'afdb' }).encoding).toMatchObject({ defaultValue: 'bcif' });
    expect(Object.keys(pdb)).toEqual(expect.arrayContaining(['asTrajectory', 'type', 'preset', 'visuals']));
  });

  it("a server's choice another server lacks is refused naming the field", async () => {
    p = await testStructPlugin();
    const r = await p.api.data.loadEntry({ ids: '1tqn', provider: 'rcsb', variant: 'updated' });
    expect(r).toMatchObject({ ok: false, code: 'invalid', field: 'variant' });
    const e = await p.api.data.loadEntry({ ids: '1tqn', encoding: 'xyz', provider: 'rcsb' });
    expect(e).toMatchObject({ ok: false, code: 'invalid', field: 'encoding' });
  });
});

describe("v5's options", () => {
  let p: StructPlugin | undefined;
  afterEach(async () => {
    await p?.dispose();
    p = undefined;
  });

  const make = () =>
    testStructPlugin({
      fixtures: ['1cbs_updated.cif', '1grm_updated.cif'],
      config: {
        data: {
          entries: { pdb: { label: 'PDB', url: 'fixture:{id_lower}_updated.cif', format: 'mmcif', binary: false } },
        },
      },
    });

  it('`asTrajectory`: every entry one trajectory, one structure, one step', async () => {
    p = await make();
    const r = await p.api.data.loadEntry({ ids: '1cbs 1grm', asTrajectory: true });
    if (!r.ok) throw new Error(r.message);
    const value = r.value as LoadResult;
    expect(value.structures).toHaveLength(1);
    expect(value.made.filter((m) => m.kind === 'structure')).toHaveLength(1);
    expect(p.models.history.steps.value).toHaveLength(1);
  });

  it('`type`: the structure type v5 offers (a model, not the first assembly)', async () => {
    p = await make();
    const r = await p.api.data.loadEntry({ ids: '1cbs', type: { name: 'model' } });
    if (!r.ok) throw new Error(r.message);
    const s = (r.value as LoadResult).structures[0];
    const internals = p as unknown as { host: { engine: { state: { data: { cells: Map<string, any> } } } } };
    expect(internals.host.engine.state.data.cells.get(s)?.transform.params.type.name).toBe('model');
  });

  it('`visuals: false`: the structure without a representation', async () => {
    p = await make();
    const r = await p.api.data.loadEntry({ ids: '1cbs', visuals: false });
    if (!r.ok) throw new Error(r.message);
    expect((r.value as LoadResult).made.map((m) => m.kind)).not.toContain('representation');
  });
});

// v5's names of the downloads (`DownloadStructure`'s, `DownloadDensity`'s labels).
describe("each download is named as v5's", () => {
  it('the entries: by server and file', () => {
    expect(at('pdb', '1tqn')?.label).toBe('PDBe: 1tqn (updated cif)');
    expect(at('pdb', '1tqn', { variant: 'archival' })?.label).toBe('PDBe: 1tqn (cif)');
    expect(at('pdb', '1tqn', { provider: 'rcsb' })?.label).toBe('RCSB PDB: 1tqn (bcif)');
    expect(at('pdb', '1tqn', { provider: 'rcsb', encoding: 'cif' })?.label).toBe('RCSB PDB: 1tqn (cif)');
    expect(at('pdb', '1tqn', { provider: 'pdbj' })?.label).toBe('PDBj: 1tqn (cif)');
    expect(at('pdb-ihm', '8zzc')?.label).toBe('PDB-IHM: 8ZZC');
    expect(at('pdb-ihm', '00000012')?.label).toBe('PDBDEV_00000012');
    expect(at('swissmodel', 'Q9Y2I8')?.label).toBe('SWISS-MODEL: Q9Y2I8');
    expect(at('afdb', 'Q8W3K0')?.label).toBe('AlphaFold DB: Q8W3K0');
    expect(at('model-archive', 'ma-bak-cepc-0003')?.label).toBe('Model Archive: ma-bak-cepc-0003');
    expect(at('pubchem', '2244')?.label).toBe('PubChem: 2244');
  });

  it('the maps: by source and server', () => {
    const sources = VolumeConfigDefaults().data.volume.sources;
    const label = (s: string, id: string, args: object = {}) => entryLocation(sources[s], id, args, 'pdbe')?.label;
    expect(label('pdb-xray', '1tqn')).toBe('PDBe X-ray map: 1tqn');
    expect(label('pdb-emd-ds', 'emd-8004')).toBe('PDBe EMD Density Server: emd-8004');
    expect(label('pdb-emd-ds', 'emd-8004', { provider: 'rcsb' })).toBe('RCSB PDB EMD Density Server: emd-8004');
    expect(label('pdb-xray-ds', '1tqn')).toBe('PDBe X-ray Density Server: 1tqn');
    expect(label('pdb-xray-ds', '1tqn', { provider: 'rcsb' })).toBe('RCSB PDB X-ray Density Server: 1tqn');
  });

  it("a load's download carries the name", async () => {
    const q = await testStructPlugin({
      fixtures: ['1cbs_updated.cif'],
      config: {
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
      },
    });
    try {
      const r = await q.api.data.loadEntry({ ids: '1cbs' });
      if (!r.ok) throw new Error(r.message);
      const cells = [
        ...(
          q as unknown as { host: { engine: { state: { data: { cells: Map<string, any> } } } } }
        ).host.engine.state.data.cells.values(),
      ];
      const download = cells.find((c) => c.transform.transformer.id === 'ms-plugin.download');
      expect(download?.obj?.label).toBe('PDBe: 1cbs (updated cif)');
    } finally {
      await q.dispose();
    }
  });
});

describe("v5's ids and defaults", () => {
  it("the density's sources are v5's ids in v5's order, `pdb-xray` the default; the earlier ids accepted", async () => {
    const sources = VolumeConfigDefaults().data.volume.sources;
    expect(Object.keys(sources)).toEqual(['pdb-xray', 'pdb-emd-ds', 'pdb-xray-ds', 'emdb']);
    const q = await testStructPlugin({ features: DefaultStructPluginSpec().features, replace: true });
    try {
      const def = q.commands.get('data.load-volume')!;
      const params = def.params!(q.commands.context.value, {} as never);
      expect(params.source).toMatchObject({ defaultValue: 'pdb-xray' });
      expect(params.type).toMatchObject({ defaultValue: '2fofc' });
      // an alias is the check's: an earlier id still reads its source's params
      const alias = def.params!(q.commands.context.value, { source: 'xray' } as never);
      expect(alias.detail).toBeDefined();
    } finally {
      await q.dispose();
    }
  });

  it("the structure type carries v5's bonds and editable symmetry-assembly generators; the presets keep their groups", async () => {
    const q = await testStructPlugin({ features: DefaultStructPluginSpec().features, replace: true });
    try {
      const params = q.commands.get('data.load-entry')!.params!(q.commands.context.value, {} as never);
      const type = params.type as unknown as { map(n: string): { params: Record<string, { type: string }> } };
      expect(type.map('model').params.bonds.type).toBe('mapped');
      expect(type.map('symmetry-assembly').params.generators.type).toBe('object-list');
      const preset = params.preset as unknown as { options: (readonly string[])[] };
      const grouped = q.models.presets.catalog.value.filter((p) => p.kind === 'representation' && p.group);
      for (const p of grouped) expect(preset.options.find((o) => o[0] === p.id)?.[2]).toBe(p.group);
    } finally {
      await q.dispose();
    }
  });

  it("DownloadFile's formats: the registry's first the default, then Zip and Gzip; Auto an added option", async () => {
    const q = await testStructPlugin();
    try {
      const format = q.commands.get('data.load-url')!.params!(q.commands.context.value, {} as never)
        .format as unknown as {
        defaultValue: string;
        options: [string, string][];
      };
      const ids = format.options.map((o) => o[0]);
      expect(ids.slice(-3)).toEqual(['zip', 'gzip', 'auto']);
      expect(format.defaultValue).toBe(ids[0]);
      expect(format.defaultValue).not.toBe('auto');
    } finally {
      await q.dispose();
    }
  });

  it('a zip opens each of its files through the dispatcher', async () => {
    const q = await testStructPlugin({
      features: DefaultStructPluginSpec().features,
      replace: true,
      fixtures: ['mvs/1h9t.mvsx'],
    });
    try {
      // a MolViewSpec archive: its `index.mvsj` opened from the archive reads its structure, which the tests' policy
      // refuses (never the network): the archive was read and its files dispatched
      const r = await q.api.data.loadUrl({ url: 'fixture:1h9t.mvsx', format: 'zip' });
      expect(r.ok).toBe(false);
      expect(r.message).toContain('1h9t_updated.cif');
      expect(r.message).toContain('not allowed');
    } finally {
      await q.dispose();
    }
  });

  it('`asTrajectory` on a source not of mmCIF files says so, each entry loaded alone', async () => {
    const q = await testStructPlugin({
      fixtures: ['trajectory/protein.pdb'],
      config: {
        data: { entries: { traj: { label: 'Plain PDB', url: 'fixture:{id}.pdb', format: 'pdb', binary: false } } },
      },
    });
    try {
      const r = await q.api.data.loadEntry({ ids: 'protein', source: 'traj', asTrajectory: true });
      if (!r.ok) throw new Error(r.message);
      expect((r.value as LoadResult).issues.map((i) => i.code)).toContain('struct.data.no-trajectory');
      expect((r.value as LoadResult).structures).toHaveLength(1);
    } finally {
      await q.dispose();
    }
  });
});
