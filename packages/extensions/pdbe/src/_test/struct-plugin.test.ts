/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import type { LocationColor } from '@molstar/graphics/theme/color';
import { Structure, StructureElement } from '@molstar/model/model/structure';
import type { StructExtension, StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { hemeCif, recordingAssets, testStructPlugin, trackSays } from '@molstar/struct-plugin/testing';
import { afterEach, describe, expect, it } from 'vitest';
import { PDBe, PDBeCommandIds, QualityThemeName, QualityTrackId } from '../struct-plugin.js';
import { StructureQualityReportColorTheme, ValidationColors } from '../structure-quality-report/color.js';
import { QualityLabel } from '../struct/plugin.js';

// PDBe's Struct* part (the package's `_spec`): the quality report's theme listed before the part loads, applied through
// `representation.color-by` (its report fetched for the entry: a recorded answer in PDBe's shape, never the network),
// v5's hover line; the preferred assembly and the domains from PDBe's API.

/** PDBe's residue-wise outliers for 1TQN's methionine (author 23, entity 1, chain A). */
const Outliers = {
  '1tqn': {
    molecules: [
      {
        entity_id: 1,
        chains: [
          {
            struct_asym_id: 'A',
            models: [
              {
                model_id: 1,
                residues: [
                  {
                    author_residue_number: 23,
                    author_insertion_code: '',
                    outlier_types: ['clashes', 'sidechain-outliers'],
                  },
                ],
              },
            ],
          },
        ],
      },
    ],
  },
};
const Summary = {
  '1tqn': [
    {
      assemblies: [
        { assembly_id: '1', preferred: false },
        { assembly_id: '2', preferred: true },
      ],
    },
  ],
};
const Domains = {
  '1tqn': {
    Pfam: {
      PF00067: {
        identifier: 'p450',
        name: 'Cytochrome P450',
        mappings: [{ entity_id: 1, struct_asym_id: 'A', start: { residue_number: 1 }, end: { residue_number: 1 } }],
      },
    },
  },
};

const served = () =>
  recordingAssets((url) => {
    if (url.includes('/residuewise_outlier_summary/')) return JSON.stringify(Outliers);
    if (url.endsWith('/pdb/entry/summary/1tqn')) return JSON.stringify(Summary);
    if (url.endsWith('/mappings/sequence_domains/1tqn')) return JSON.stringify(Domains);
    return undefined;
  });

/** The engine, for the tests only. */
let engine: any;
const Probe: StructExtension = {
  id: 'test-engine-probe',
  title: 'The engine, for the test',
  engineHook(ctx) {
    engine = ctx.engine;
  },
};

let plugin: StructPlugin | undefined;
afterEach(async () => {
  await plugin?.dispose();
  plugin = undefined;
});

const state = (p: StructPlugin) => p.extensions.list.value.find((e) => e.id === 'pdbe')?.state;
type Outcome = { ok: boolean; message?: string; value?: unknown };
const run = (p: StructPlugin, id: string, args: object) =>
  p.commands.run(id as never, args as never, { origin: 'person' } as never) as Promise<Outcome>;

async function setup(cif = hemeCif().replace(/HEME/g, '1TQN'), assets = served()) {
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [PDBe, Probe],
    assets,
    config: { security: { host: 'app' } as never },
  });
  const r = await plugin.api.data.loadData({ data: cif, format: 'mmcif' }, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  await plugin.settle();
  const structure = plugin.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
  return { p: plugin, structure, assets };
}

describe('PDBe (Struct*)', () => {
  it('lists the quality theme in the catalog before the part loads, applying where v5’s does (a PDB entry)', async () => {
    const { p, structure } = await setup();
    expect(state(p)).toBe('stub');
    const row = p.models.themes.catalog.value.find((t) => t.name === QualityThemeName);
    expect(row).toMatchObject({ label: 'Structure Quality Report', category: 'Validation' });
    const applies = PDBe.stub.themes!.find((t) => t.name === QualityThemeName)!.applies!;
    expect(applies(p.models.scene.structureData(structure)!)).toBe(true);
    // the pickers' choices read the stub's `applies` (plugin › Themes › Catalog): offered before the part loads
    const offered = (q: StructPlugin, s: string) =>
      q.models.themes.choices({ structures: [s] }).some((t) => t.name === QualityThemeName);
    expect(offered(p, structure)).toBe(true);
    expect(state(p)).toBe('stub');
    await p.dispose();
    const { p: q, structure: s } = await setup(hemeCif());
    expect(applies(q.models.scene.structureData(s)!)).toBe(false);
    expect(offered(q, s)).toBe(false);
  });

  it('colored by it: the part loads, the report is fetched for the entry, the hover line is v5’s', async () => {
    const { p, structure, assets } = await setup();
    const r = await run(p, 'representation.color-by', { target: 'all', theme: QualityThemeName });
    expect(r.ok, r.message).toBe(true);
    await p.settle();
    expect(state(p)).toBe('loaded');
    expect(assets.reads.some((u) => u.includes('/residuewise_outlier_summary/') && u.endsWith('/1tqn'))).toBe(true);
    const data = p.models.scene.structureData(structure)!;
    const unit = data.units.find((u) => u.model.atomicHierarchy.residueAtomSegments.index[u.elements[0]] === 0)!;
    const at = (i: number) => ({ structure: data, elements: [{ unit, indices: [i] }] });
    const line = (i: number) => QualityLabel.line({} as never, { loci: () => at(i) as never } as never)?.text;
    expect(line(0)).toBe('Validation: clashes, sidechain-outliers');
  });

  it('the issues track: added, the report is fetched once; its cell is the hover line’s words; a failed fetch adds none', async () => {
    const { p, structure, assets } = await setup();
    expect(p.models.sequence.band(structure).tracks).not.toContain(QualityTrackId);
    const r = await run(p, 'sequence.add-track', { structure, track: QualityTrackId });
    expect(r.ok, r.message).toBe(true);
    await p.settle();
    expect(assets.reads.filter((u) => u.includes('/residuewise_outlier_summary/'))).toHaveLength(1);
    const data = p.models.scene.structureData(structure)!;
    const loci = { structure: data, elements: [{ unit: data.units[0], indices: [0] }] };
    const line = QualityLabel.line({} as never, { loci: () => loci as never } as never)?.text;
    expect(line).toBe('Validation: clashes, sidechain-outliers');
    expect(`Validation: ${trackSays(p, QualityTrackId, 0)}`).toBe(line);
    await p.dispose();

    const { p: q, structure: s } = await setup(
      hemeCif().replace(/HEME/g, '1TQN'),
      recordingAssets(() => undefined),
    );
    expect((await run(q, 'sequence.add-track', { structure: s, track: QualityTrackId })).message).toMatch(/from PDBe/);
    expect(q.models.sequence.band(s).tracks).not.toContain(QualityTrackId);
  });

  it('the issues track by the author’s numbers with insertion codes, a residue not modeled between', async () => {
    // the repository's INS1: authors' 50, 51, 52, 52A, 52B, 53 …; its residue 51 taken out of the model here
    const file = readFileSync(new URL('../../../../../data/examples/ins1.cif', import.meta.url), 'utf8');
    const cif = file
      .split('\n')
      .filter((l) => !/^ATOM .* VAL /.test(l))
      .join('\n')
      .replace(/INS1/g, '1INS');
    const residue = (n: number, ins: string, ...issues: string[]) => ({
      author_residue_number: n,
      author_insertion_code: ins,
      outlier_types: issues,
    });
    const residues = [residue(52, '', 'clashes'), residue(52, 'A', 'RSRZ', 'clashes'), residue(53, '', 'rama')];
    const molecules = [{ entity_id: 1, chains: [{ struct_asym_id: 'A', models: [{ model_id: 1, residues }] }] }];
    const { p, structure } = await setup(
      cif,
      recordingAssets((url) =>
        url.includes('/residuewise_outlier_summary/') ? JSON.stringify({ '1ins': { molecules } }) : undefined,
      ),
    );
    const r = await run(p, 'sequence.add-track', { structure, track: QualityTrackId });
    expect(r.ok, r.message).toBe(true);
    await p.settle();
    const says = [0, 1, 2, 3, 4, 5].map((i) => trackSays(p, QualityTrackId, i));
    expect(says).toEqual(['No Issues', undefined, 'clashes', 'RSRZ, clashes', 'No Issues', 'rama']);
    const bars: number[][] = [];
    const walk = (n: any) => {
      if (n.kind === 'values') bars.push([...n.params.values].slice(0, 6));
      for (const c of n.children ?? []) walk(c);
    };
    walk(p.models.sequence.current!.spec.root.value);
    expect(bars).toEqual([[0, Number.NaN, 1, 2, 0, 1]]);
  });

  it('each model of a file has its own issues, read from one report: the track’s bars and the label’s', async () => {
    const file = readFileSync(new URL('../../../../../data/examples/ins1.cif', import.meta.url), 'utf8');
    const atoms = file.split('\n').filter((l) => l.startsWith('ATOM'));
    const second = atoms.map((l, i) => l.replace(/^ATOM \d+/, `ATOM ${atoms.length + i + 1}`).replace(/ 1$/, ' 2'));
    const last = atoms[atoms.length - 1];
    const cif = file.replace(last, () => `${last}\n${second.join('\n')}`).replace(/INS1/g, '1INS');
    const model = (model_id: number, n: number) => ({
      model_id,
      residues: [{ author_residue_number: n, author_insertion_code: '', outlier_types: ['clashes'] }],
    });
    const molecules = [{ entity_id: 1, chains: [{ struct_asym_id: 'A', models: [model(1, 50), model(2, 53)] }] }];
    const assets = recordingAssets((url) =>
      url.includes('/residuewise_outlier_summary/') ? JSON.stringify({ '1ins': { molecules } }) : undefined,
    );
    const { p, structure } = await setup(cif, assets);
    expect((await run(p, 'sequence.add-track', { structure, track: QualityTrackId })).ok).toBe(true);
    await p.settle();
    const says = () => [0, 5].map((i) => trackSays(p, QualityTrackId, i));
    expect(says()).toEqual(['clashes', 'No Issues']);
    expect((await run(p, 'structure.set-model', { structure, model: 1 })).ok).toBe(true);
    await p.settle();
    expect(says()).toEqual(['No Issues', 'clashes']);
  });

  it('a model the report does not hold is not one without issues: the track, the line and the color', async () => {
    const file = readFileSync(new URL('../../../../../data/examples/ins1.cif', import.meta.url), 'utf8');
    const atoms = file.split('\n').filter((l) => l.startsWith('ATOM'));
    const second = atoms.map((l, i) => l.replace(/^ATOM \d+/, `ATOM ${atoms.length + i + 1}`).replace(/ 1$/, ' 2'));
    const last = atoms[atoms.length - 1];
    const cif = file.replace(last, () => `${last}\n${second.join('\n')}`).replace(/INS1/g, '1INS');
    const residues = [{ author_residue_number: 50, author_insertion_code: '', outlier_types: ['clashes'] }];
    const molecules = [{ entity_id: 1, chains: [{ struct_asym_id: 'A', models: [{ model_id: 1, residues }] }] }];
    const assets = recordingAssets((url) =>
      url.includes('/residuewise_outlier_summary/') ? JSON.stringify({ '1ins': { molecules } }) : undefined,
    );
    const { p, structure } = await setup(cif, assets);
    expect((await run(p, 'sequence.add-track', { structure, track: QualityTrackId })).ok).toBe(true);
    await p.settle();
    const data = () => p.models.scene.structureData(structure)!;
    const says = () => {
      const s = data();
      const at = StructureElement.Location.create(s, s.units[0], s.units[0].elements[0]);
      const loci = Structure.toStructureElementLoci(s);
      const theme = StructureQualityReportColorTheme({ structure: s }, { type: { name: 'issue-count', params: {} } });
      return [
        trackSays(p, QualityTrackId, 5),
        (QualityLabel.line({} as never, { loci: () => loci } as never) as { text: string }).text,
        (theme.color as LocationColor)(at, false),
      ];
    };
    expect(says()).toEqual(['No Issues', 'Validation: clashes', ValidationColors[2]]);
    expect((await run(p, 'structure.set-model', { structure, model: 1 })).ok).toBe(true);
    await p.settle();
    expect(says()).toEqual(['Not in the report', 'Validation: Not in the report', ValidationColors[0]]);
  });

  it('a failed report fetch fails the command with the service’s error: the previous coloring stays', async () => {
    const { p } = await setup(
      hemeCif().replace(/HEME/g, '1TQN'),
      recordingAssets(() => undefined),
    );
    const colorThemes = () =>
      [...engine.state.data.cells.values()]
        .filter((c: any) => c.transform.transformer.id.endsWith('structure-representation-3d'))
        .map((c: any) => c.transform.params.colorTheme.name);
    const before = colorThemes();
    const steps = p.models.history.steps.value.length;
    expect(before.length).toBeGreaterThan(0);
    const r = await run(p, 'representation.color-by', { target: 'all', theme: QualityThemeName });
    expect(r.ok).toBe(false);
    expect(r.message).toMatch(/Not served/);
    await p.settle();
    expect(colorThemes()).toEqual(before);
    // no step is left for the failed run
    expect(p.models.history.steps.value.length).toBe(steps);
  });

  it('the preferred assembly and the domains: PDBe’s answer, a read (no step)', async () => {
    const { p, structure, assets } = await setup();
    const steps = p.models.history.steps.value.length;
    const a = await run(p, PDBeCommandIds.preferredAssembly, { structure });
    expect(a.ok, a.message).toBe(true);
    expect(a.value).toEqual({ assembly: '2', from: 'PDBe' });
    const d = await run(p, PDBeCommandIds.domains, { structure });
    expect(d.value).toEqual([
      {
        db: 'Pfam',
        code: 'PF00067',
        identifier: 'p450',
        name: 'Cytochrome P450',
        entity: '1',
        chain: 'A',
        begin: 1,
        end: 1,
      },
    ]);
    expect(p.models.history.steps.value.length).toBe(steps);
    expect(assets.reads.filter((u) => u.includes('/pdbe/api/')).length).toBeGreaterThanOrEqual(2);
  });

  it('a file with the extended id: PDBe’s answers, keyed by the short one, are found', async () => {
    const { p, structure, assets } = await setup(hemeCif().replace(/HEME/g, 'pdb_00001tqn'));
    const a = await run(p, PDBeCommandIds.preferredAssembly, { structure });
    expect(a.value).toEqual({ assembly: '2', from: 'PDBe' });
    const r = await run(p, 'representation.color-by', { target: 'all', theme: QualityThemeName });
    expect(r.ok, r.message).toBe(true);
    await p.settle();
    const data = p.models.scene.structureData(structure)!;
    const at = { structure: data, elements: [{ unit: data.units[0], indices: [0] }] };
    expect(QualityLabel.line({} as never, { loci: () => at as never } as never)?.text).toContain('clashes');
    expect(assets.reads.some((u) => u.includes('/residuewise_outlier_summary/'))).toBe(true);
  });

  it('the file’s own category first: no read', async () => {
    const cif = `${hemeCif().replace(/HEME/g, '1TQN')}_pdbe_preferred_assembly.assembly_id 3\n`;
    const { p, structure, assets } = await setup(cif);
    const a = await run(p, PDBeCommandIds.preferredAssembly, { structure });
    expect(a.value).toEqual({ assembly: '3', from: 'file' });
    expect(assets.reads.some((u) => u.includes('/entry/summary/'))).toBe(false);
  });
});
