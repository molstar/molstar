/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { VolumeConfigDefaults } from '../../features/volume/config.js';
import type { StructPlugin } from '../../plugin.js';
import { testStructPlugin } from '../../testing.js';
import { DataConfigDefaults } from '../config.js';
import { entryLocation } from '../entries.js';
import type { LoadResult } from '../types.js';

const entries = DataConfigDefaults().data.entries;
const at = (source: string, id: string, args: object = {}, fallback = 'pdbe') =>
  entryLocation(entries[source], id, args, fallback);

// Every URL below is the one v5's `DownloadStructure` builds (`packages/plugin/core/src/state/actions/structure.ts`).
describe("data.load-entry builds v5's URLs, offline", () => {
  it('PDB at PDBe: Updated (bcif) by default, Updated, Archival', () => {
    expect(at('pdb', '1TQN')).toEqual({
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
    expect(at('swissmodel', 'q9y2i8')).toEqual({
      id: 'q9y2i8',
      url: 'https://swissmodel.expasy.org/repository/uniprot/Q9Y2I8.pdb',
      binary: false,
    });
    expect(entries.swissmodel.format).toBe('pdb');
  });

  it('AlphaFold DB: the prediction API read first, its bcifUrl or cifUrl; a version suffix dropped', () => {
    expect(at('afdb', 'Q8W3K0')).toEqual({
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

// v5's `DownloadDensity` (`packages/plugin/core/src/state/actions/volume.ts`).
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

  it('the density servers, PDBe and RCSB PDB, with the detail', () => {
    expect(vol('xray', '1TQN')).toBe('https://www.ebi.ac.uk/pdbe/densities/x-ray/1tqn/cell?detail=3');
    expect(vol('xray', '1TQN', { provider: 'rcsb' }, 5)).toBe('https://maps.rcsb.org/x-ray/1tqn/cell?detail=5');
    expect(vol('emd-ds', 'EMD-8004')).toBe('https://www.ebi.ac.uk/pdbe/densities/emd/emd-8004/cell?detail=3');
    expect(vol('emd-ds', 'emd-8004', { provider: 'rcsb' })).toBe('https://maps.rcsb.org/em/emd-8004/cell?detail=3');
  });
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
