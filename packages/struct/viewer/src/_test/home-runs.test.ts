/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { gzipSync } from 'node:zlib';
import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { LoadResult, StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { entryLocation } from '@molstar/struct-plugin/load/entries';
import { ccp4Map, densityServerCif, recordingAssets, testStructPlugin } from '@molstar/struct-plugin/testing';
import { HomeModel, type HomeWell } from '../views/home/home-model.js';

// v5's load actions run end to end from Home (viewer › Home › Fidelity), never the network: each well as a person
// leaves it (v5's defaults and example ids; a source or server picked), run through its command on the app's read
// policy, over a recording fetch port that answers each URL with a fixture of its kind. Each run: the URL requested
// (the entry's as `entryLocation` builds it, v5's by the URL table), the format parsed, the scene it makes.

const Examples = new URL('../../../../../data/examples/', import.meta.url);
const fixture = (name: string) => new Uint8Array(readFileSync(new URL(name, Examples)));

/** AlphaFold DB's prediction index: the file it names. */
const AfdbFile = 'https://alphafold.ebi.ac.uk/files/AF-Q8W3K0-F1-model_v4.bcif';

/** PubChem's 3D conformer (MOL): water. */
const Water = `water
  test

  3  2  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    0.9572    0.0000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
   -0.2400    0.9266    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
  1  3  1  0  0  0  0
M  END
`;

/** A server for every kind a load asks for: the bytes of a fixture of that kind, by the URL's shape. */
function serve(url: string): Uint8Array | string | undefined {
  if (url.includes('/api/prediction/')) return JSON.stringify([{ bcifUrl: AfdbFile, cifUrl: `${AfdbFile}.cif` }]);
  if (url.includes('pubchem.ncbi.nlm.nih.gov')) return Water;
  // an EM entry's one channel (`/em/` at RCSB, `/emd/` at PDBe), X-ray's two
  if (/\/cell\?detail=\d$/.test(url)) return densityServerCif({ channels: /\/emd?\//.test(url) ? ['EM'] : undefined });
  if (url.endsWith('.map.gz')) return gzipSync(ccp4Map('emd').bytes);
  if (url.endsWith('.ccp4')) return ccp4Map('map').bytes;
  if (url.endsWith('.bcif')) return fixture('1cbs_full.bcif');
  if (url.endsWith('.cif')) return fixture('1cbs_updated.cif');
  if (url.endsWith('.pdb')) return fixture('trajectory/protein.pdb');
  if (url.endsWith('.dcd')) return fixture('trajectory/protein.dcd');
  return undefined;
}

const recorded = recordingAssets(serve);
let plugin: StructPlugin;
let home: HomeModel;
beforeAll(async () => {
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    assets: recorded,
    // the app's read policy (plugin › Security › Defaults): a person's download reads any public host
    config: { security: { host: 'app' } },
  });
  home = new HomeModel({ plugin, shows: () => false, openScene: () => {} });
});
afterAll(async () => {
  home?.dispose();
  await plugin?.dispose();
});
afterEach(async () => {
  await plugin.commands.run('session.clear', { confirm: true });
  await plugin.settle();
});

const well = (command: string) => home.wells.value.find((w) => w.action.command === command)!;

/** A person picks `source` in the well (its case's held values), then `edits` by path. */
function pick(w: HomeWell, source: string, edits: Record<string, unknown> = {}) {
  const form = w.form!;
  const mapped = form.params.source as PD.Mapped<any>;
  form.setAt('source', { name: source, params: mapped.map(source).defaultValue });
  for (const [path, v] of Object.entries(edits)) form.setAt(path, v);
}

/** Runs the well: the reads it made, and what it made. */
async function run(w: HomeWell) {
  const from = recorded.reads.length;
  const r = await w.run();
  await plugin.settle();
  if (!r?.ok) throw new Error(`${r?.message} ${JSON.stringify((r as { detail?: unknown })?.detail)}`);
  const made = (r.value as LoadResult).made.map((m) => m.kind);
  return { reads: recorded.reads.slice(from), made };
}

/** The engine under the plugin (what a data node is: no scene node). */
const engine = () =>
  (plugin as unknown as { host: { engine: { state: { data: { cells: Map<string, any> } } } } }).host.engine;

/** A volume representation's iso value, as the engine holds it. */
const isoOf = (ref: string) =>
  (
    plugin as unknown as { host: { engine: { state: { data: { cells: Map<string, any> } } } } }
  ).host.engine.state.data.cells.get(ref)?.transform.params.type.params.isoValue;

const entries = () => plugin.config.data.entries;
const volumes = () => plugin.config.data.volume.sources;

describe('Download structure: each source and server from Home, a structure with its preset', () => {
  const cases: [string, string, Record<string, unknown>, object][] = [
    ['pdb', 'PDBe, Updated (bcif)', {}, {}],
    [
      'pdb',
      'RCSB PDB, bcif',
      { 'source:pdb/provider/server': { name: 'rcsb', params: { encoding: 'bcif' } } },
      { provider: 'rcsb' },
    ],
    ['pdb', 'PDBj', { 'source:pdb/provider/server': { name: 'pdbj', params: {} } }, { provider: 'pdbj' }],
    ['pdb-ihm', 'bcif', {}, {}],
    ['swissmodel', 'PDB', {}, {}],
    ['afdb', 'bcif, by its index', {}, {}],
    ['model-archive', 'cif', {}, {}],
  ];

  it.each(cases)('%s (%s)', async (source, _what, edits, args) => {
    const w = well('data.load-entry');
    pick(w, source, edits);
    const { reads, made } = await run(w);
    const id = entries()[source].id!.example!;
    const at = entryLocation(entries()[source], id, args, plugin.config.data.providers.pdb)!;
    expect(reads[0]).toBe(at.url);
    if (at.index) expect(reads).toContain(AfdbFile);
    expect(made).toContain('structure');
    expect(made.some((k) => k.endsWith('representation'))).toBe(true);
  });

  it('PubChem: both example ids, each a MOL conformer', async () => {
    const w = well('data.load-entry');
    pick(w, 'pubchem');
    const { reads, made } = await run(w);
    expect(reads).toEqual([
      'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/CID/2244/record/SDF/?record_type=3d',
      'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/CID/2245/record/SDF/?record_type=3d',
    ]);
    expect(made.filter((k) => k === 'structure')).toHaveLength(2);
  });
});

describe('Download density: each source from Home, a volume with its isosurface at 1.5 σ', () => {
  const cases: [string, Record<string, unknown>, object, number][] = [
    ['pdb-xray', {}, {}, 1],
    ['pdb-xray', { 'source:pdb-xray/type': 'fofc' }, { type: 'fofc' }, 1],
    ['pdb-xray-ds', {}, {}, 2],
    ['pdb-xray-ds', { 'source:pdb-xray-ds/provider/server': 'rcsb' }, { provider: 'rcsb' }, 2],
    ['pdb-emd-ds', {}, {}, 1],
    ['emdb', {}, {}, 1],
  ];

  it.each(cases)('%s %j', async (source, edits, args, count) => {
    const w = well('data.load-volume');
    pick(w, source, edits);
    const { reads, made } = await run(w);
    const id = volumes()[source].id!.example!;
    const at = entryLocation(volumes()[source], id, args, plugin.config.data.providers.pdb, { detail: 3 })!;
    expect(reads[0]).toBe(at.url);
    expect(made.filter((k) => k === 'volume')).toHaveLength(count);
    expect(made.filter((k) => k === 'volume-representation')).toHaveLength(count);
    const [v] = plugin.models.volumes.value;
    expect(v.stats.max).toBeCloseTo(1, 4);
    expect(isoOf(v.representations[0])).toEqual({ kind: 'relative', relativeValue: 1.5 });
    if (source === 'pdb-emd-ds') {
      // v5's dscif reader asks the EMDB header for the entry's recommended level (not served: the level stays 1.5 σ)
      expect(reads).toContain('https://files.wwpdb.org/pub/emdb/structures/EMD-8004/header/emd-8004.xml');
    }
  });
});

describe('the other wells', () => {
  it('Download file: the URL typed, its format read, a structure', async () => {
    const w = well('data.load-url');
    w.form!.setAt('url', 'https://files.example.org/1cbs.bcif');
    w.form!.setAt('format', 'mmcif');
    w.form!.setAt('isBinary', true);
    const { reads, made } = await run(w);
    expect(reads[0]).toBe('https://files.example.org/1cbs.bcif');
    expect(made).toContain('structure');
  });

  it("Download: v5's example URL as the well leaves it, one data node, nothing parsed", async () => {
    const w = well('data.download');
    // the well as a person finds it (the other Download case may have typed in it before)
    w.form!.reset();
    const { reads, made } = await run(w);
    expect(reads).toEqual(['https://www.ebi.ac.uk/pdbe/static/entry/1cbs_updated.cif']);
    expect(made).toEqual([]);
    const nodes = [...engine().state.data.cells.values()].filter(
      (c) => c.transform.transformer.id === 'ms-plugin.download',
    );
    expect(nodes.map((c) => c.transform.params.url.url)).toEqual([
      'https://www.ebi.ac.uk/pdbe/static/entry/1cbs_updated.cif',
    ]);
    expect(nodes[0].obj?.type.name).toBe('Response Data');
    expect(plugin.models.scene.roots.value.filter((n) => n.kind === 'structure')).toEqual([]);
  });

  it('Download: a URL as bytes (asResponse off, isBinary on), labelled', async () => {
    const w = well('data.download');
    // the well as a person finds it (the other Download case may have typed in it before)
    w.form!.reset();
    w.form!.setAt('url', 'https://files.example.org/1cbs.bcif');
    w.form!.setAt('label', 'raw');
    w.form!.setAt('asResponse', false);
    w.form!.setAt('isBinary', true);
    const { reads } = await run(w);
    expect(reads).toEqual(['https://files.example.org/1cbs.bcif']);
    const node = [...engine().state.data.cells.values()].find(
      (c) => c.transform.transformer.id === 'ms-plugin.download',
    )!;
    expect(node.obj?.label).toBe('raw');
    expect(node.obj?.data).toBeInstanceOf(Uint8Array);
  });

  it('Load trajectory: a model and coordinates by URL, one structure', async () => {
    const w = well('data.load-trajectory');
    w.form!.setAt('source', {
      name: 'url',
      params: {
        model: { url: 'https://md.example.org/protein.pdb', format: 'pdb', isBinary: false },
        coordinates: { url: 'https://md.example.org/protein.dcd', format: 'dcd' },
      },
    });
    const { reads, made } = await run(w);
    expect(reads).toEqual(['https://md.example.org/protein.pdb', 'https://md.example.org/protein.dcd']);
    expect(made).toContain('structure');
  });

  it("Load trajectory's periodic box is where v5 has it: an .xsc opened after the trajectory (Open files)", async () => {
    const w = well('data.load-trajectory');
    w.form!.setAt('source', {
      name: 'url',
      params: {
        model: { url: 'https://md.example.org/protein.pdb', format: 'pdb', isBinary: false },
        coordinates: { url: 'https://md.example.org/protein.dcd', format: 'dcd' },
      },
    });
    await run(w);
    const xsc = '#$LABELS step a_x a_y a_z b_x b_y b_z c_x c_y c_z o_x o_y o_z\n0 60 0 0 0 60 0 0 0 60 0 0 0\n';
    const r = await home.openFiles([new File([xsc], 'protein.xsc')]);
    await plugin.settle();
    expect(r?.ok).toBe(true);
    const ids = [...engine().state.data.cells.values()].map((c) => c.transform.transformer.id);
    expect(ids).toContain('ms-plugin.coordinates-with-boxes');
  });

  it('Open files: a picked file opens at once, nothing read over the network', async () => {
    const from = recorded.reads.length;
    const r = await home.openFiles([new File([fixture('1crn.cif')], '1crn.cif')]);
    expect(r?.ok).toBe(true);
    expect(recorded.reads.length).toBe(from);
    expect(plugin.models.scene.roots.value.map((n) => n.kind)).toContain('structure');
  });
});
