// @vitest-environment jsdom
/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { StateTransformer } from '@molstar/core/state';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { ColorTheme, type LocationColor } from '@molstar/graphics/theme/color';
import { type Location, NullLocation } from '@molstar/model/model/location';
import { type ResidueIndex, StructureElement, Unit } from '@molstar/model/model/structure';
import { type StructExtension, type StructPlugin, lineText } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { hemeCif, recordingAssets, testStructPlugin, trackSays } from '@molstar/struct-plugin/testing';
import { sphereCif, withSecondModel } from '@molstar/struct-plugin/testing-cifs';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { Rcsb, RcsbCommandIds, ValidationThemes, ValidationTracks } from '../struct-plugin.js';
import { ValidationLabel } from '../struct/plugin.js';
import { DensityFitColorTheme } from '../validation-report/color/density-fit.js';
import { GeometryQualityColorTheme } from '../validation-report/color/geometry-quality.js';
import { RandomCoilIndexColorTheme } from '../validation-report/color/random-coil-index.js';
import { ValidationReportProvider } from '../validation-report/prop.js';

// RCSB's Struct* part (the package's `_spec`): the three themes and v5's presets listed before the part loads; the
// geometry quality applied through `representation.color-by` (the report fetched for the entry: a recorded answer in
// wwPDB's XML, never the network; XML needs the DOM's parser, hence jsdom), v5's hover lines, the clashes' commands.

/** wwPDB's validation XML for 1TQN's methionine (author A 23): a rotamer outlier and a clash of its SD with the heme's iron; RSRZ 1.5. */
const ReportXml = `<?xml version="1.0" encoding="UTF-8"?>
<wwPDB-validation-information>
  <Entry pdbid="1tqn"/>
  <ModelledSubgroup model="1" chain="A" resname="MET" resnum="23" icode=" " altcode=" " seq="M" rsrz="1.5" rota="OUTLIER">
    <clash atom="SD" cid="1" clashmag="0.5" dist="2.1"/>
  </ModelledSubgroup>
  <ModelledSubgroup model="1" chain="A" resname="HEM" resnum="508" icode=" " altcode=" " seq="." rscc="0.9">
    <clash atom="FE" cid="1" clashmag="0.5" dist="2.1"/>
  </ModelledSubgroup>
</wwPDB-validation-information>`;

const served = () =>
  recordingAssets((url) => (url.endsWith('/validation/view/1tqn_validation.xml') ? ReportXml : undefined));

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

const state = (p: StructPlugin) => p.extensions.list.value.find((e) => e.id === 'rcsb')?.state;
type Outcome = { ok: boolean; message?: string; value?: unknown };
const run = (p: StructPlugin, id: string, args: object) =>
  p.commands.run(id as never, args as never, { origin: 'person' } as never) as Promise<Outcome>;

async function setup(cif = hemeCif().replace(/HEME/g, '1TQN'), assets = served()) {
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [Rcsb, Probe],
    assets,
    config: { security: { host: 'app' } as never },
  });
  const r = await plugin.api.data.loadData({ data: cif, format: 'mmcif' }, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  await plugin.settle();
  const structure = plugin.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
  return { p: plugin, structure, assets };
}

describe('RCSB validation report (Struct*)', () => {
  it('the themes in the catalog and v5’s presets in the list before the part loads', async () => {
    const { p, structure } = await setup();
    expect(state(p)).toBe('stub');
    const themes = p.models.themes.catalog.value.filter((t) => t.category === 'Validation').map((t) => t.name);
    expect(themes).toEqual(expect.arrayContaining(Object.values(ValidationThemes)));
    const presets = p.models.presets.catalog.value.map((x) => x.title);
    expect(presets).toEqual(
      expect.arrayContaining([
        'Validation Report (Geometry Quality)',
        'Validation Report (Density Fit)',
        'Validation Report (Random Coil Index)',
      ]),
    );
    // where v5 applies them: a PDB entry; the density fit only for X-ray, the random coil index only for NMR
    const data = p.models.scene.structureData(structure)!;
    const applies = Object.fromEntries(Rcsb.stub.themes!.map((t) => [t.name, t.applies!(data)]));
    expect(applies).toEqual({
      [ValidationThemes.geometryQuality]: true,
      [ValidationThemes.densityFit]: false,
      [ValidationThemes.randomCoilIndex]: false,
    });
    expect(state(p)).toBe('stub');
  });

  it.each([
    ['rcsb.show-clashes', {}],
    ['representation.color-by', { target: 'all', theme: ValidationThemes.geometryQuality }],
  ])('%s: the report is read before the lane, once: another edit runs meanwhile', async (id, args) => {
    let answer!: () => void;
    const answered = new Promise<void>((r) => (answer = r));
    const assets = recordingAssets(
      (url) => (url.endsWith('1tqn_validation.xml') ? ReportXml : undefined),
      () => answered,
    );
    const { p, structure } = await setup(undefined, assets);
    const r = run(p, id, id === 'rcsb.show-clashes' ? { structure } : args);
    await vi.waitUntil(() => assets.reads.length === 1);
    expect(p.commands.running.value).toBeUndefined();
    expect((await p.commands.group('Edit', async () => {})).ok).toBe(true);
    answer();
    expect(await r).toMatchObject({ ok: true });
    await p.settle();
    expect(assets.reads).toHaveLength(1);
  });

  it('the report read ahead is not the structure’s until the command’s turn', async () => {
    const attach = vi.spyOn(ValidationReportProvider, 'attach');
    const { p, structure } = await setup();
    const report = () => ValidationReportProvider.get(p.models.scene.structureData(structure)!.model).value;
    let end!: () => void;
    const edit = p.commands.group('Edit', () => new Promise<void>((r) => (end = r)));
    const r = run(p, 'representation.color-by', { target: 'all', theme: ValidationThemes.geometryQuality });
    await vi.waitUntil(() => attach.mock.settledResults[0]?.type === 'fulfilled');
    await new Promise((next) => setTimeout(next));
    expect(report()).toBeUndefined();
    end();
    await edit;
    expect(await r).toMatchObject({ ok: true });
    expect(report()).toBeDefined();
  });

  it('a command stopped while the report is read: the read ends, and it has not failed', async () => {
    let answer!: () => void;
    const answered = new Promise<void>((r) => (answer = r));
    const assets = recordingAssets(
      (url) => (url.endsWith('1tqn_validation.xml') ? ReportXml : undefined),
      () => answered,
    );
    const signals: (AbortSignal | undefined)[] = [];
    const watched = Object.assign(
      () => {
        const { manager } = assets();
        const resolve = manager.resolve.bind(manager);
        manager.resolve = (asset, type, options) => {
          if (typeof options === 'object') signals.push(options.signal);
          return resolve(asset, type, options);
        };
        return { manager };
      },
      { reads: assets.reads },
    );
    const { p, structure } = await setup(undefined, watched);
    const stop = new AbortController();
    const options = { origin: 'person', signal: stop.signal };
    const r = p.commands.run(RcsbCommandIds.showClashes as never, { structure } as never, options as never);
    await vi.waitUntil(() => assets.reads.length === 1);
    stop.abort();
    expect(signals.at(-1)?.aborted).toBe(true);
    answer();
    const outcome = (await (r as Promise<Outcome & { code?: string }>)) ?? {};
    expect(outcome.ok).toBe(false);
    expect(outcome.code).not.toBe('struct.properties.failed');
  });

  it('a report given by hand is shown, of a file that is no entry of the PDB', async () => {
    const assets = recordingAssets((url) => (url.endsWith('/heme_validation.xml') ? ReportXml : undefined));
    const { p, structure } = await setup(hemeCif(), assets);
    const { model } = p.models.scene.structureData(structure)!;
    const context = { runtime: SyncRuntimeContext, assetManager: assets().manager };
    await ValidationReportProvider.attach(context, model);
    const selected = await run(p, RcsbCommandIds.selectClashes, { structure });
    expect(selected.ok, selected.message).toBe(true);
    expect(p.models.selection.summary.value.count).toMatchObject({ atoms: 7, residues: 2 });
  });

  it('colored by geometry quality: the part loads, the report is fetched, the hover lines are v5’s', async () => {
    const { p, structure, assets } = await setup();
    const r = await run(p, 'representation.color-by', { target: 'all', theme: ValidationThemes.geometryQuality });
    expect(r.ok, r.message).toBe(true);
    await p.settle();
    expect(state(p)).toBe('loaded');
    expect(assets.reads.filter((u) => u.endsWith('1tqn_validation.xml'))).toHaveLength(1);
    const data = p.models.scene.structureData(structure)!;
    const unit = data.units[0];
    const loci = { kind: 'element-loci', structure: data, elements: [{ unit, indices: [0, 1, 2, 3, 4] }] };
    const line = ValidationLabel.line({} as never, { loci: () => loci as never } as never)?.text ?? '';
    expect(line).toContain('Geometry Quality <small>(1 Residue)</small>: rotamer-outlier, clash');
    expect(line).toContain('Real-Space R Z-score <small>(1 Residue)</small>: 1.50');
    // the methionine's RSRZ and the heme's RSCC: two lines of the density fit, never run together as text
    const both = {
      kind: 'element-loci',
      structure: data,
      elements: data.units.map((u) => ({ unit: u, indices: Array.from(u.elements, (_, i) => i) })),
    };
    const two = ValidationLabel.line({} as never, { loci: () => both as never } as never)!;
    expect(lineText(two)).toMatch(/: 1\.50 Real-Space Correlation Coefficient/);
  });

  /** The three themes of a structure colored by one of them, so that its report is read. */
  async function themes(cif: string) {
    const { p, structure } = await setup(cif);
    const r = await run(p, 'representation.color-by', { target: 'all', theme: ValidationThemes.geometryQuality });
    expect(r.ok, r.message).toBe(true);
    await p.settle();
    const data = () => p.models.scene.structureData(structure)!;
    const create = () => [
      GeometryQualityColorTheme({ structure: data() }, { ignore: [] }),
      DensityFitColorTheme({ structure: data() }, {}),
      RandomCoilIndexColorTheme({ structure: data() }, {}),
    ];
    return { p, structure, data, create };
  }

  it('the themes: none for a coarse element beside the atoms', async () => {
    const { data, create } = await themes(`${hemeCif().replace(/HEME/g, '1TQN')}${sphereCif}`);
    const s = data();
    const { rci } = ValidationReportProvider.get(s.models[0]).value!;
    rci.set(0 as ResidueIndex, 0.3);
    const [atom, sphere] = [true, false].map((isAtomic) => {
      const unit = s.units.find((u) => Unit.isAtomic(u) === isAtomic)!;
      return StructureElement.Location.create(s, unit, unit.elements[0]);
    });
    for (const theme of create()) {
      const color = (l: Location) => (theme.color as LocationColor)(l, false);
      expect(color(sphere)).toBe(color(NullLocation));
      expect(color(atom)).not.toBe(color(NullLocation));
    }
  });

  it('the themes of another model of the file are other themes: what is drawn is colored again', async () => {
    const { p, structure, create } = await themes(withSecondModel(hemeCif().replace(/HEME/g, '1TQN')));
    const first = create();
    const areEqual = () => create().map((t, i) => ColorTheme.areEqual(first[i], t));
    expect(areEqual()).toEqual([true, true, true]);
    const set = await run(p, 'structure.set-model', { structure, model: 1 });
    expect(set.ok, set.message).toBe(true);
    await p.settle();
    expect(areEqual()).toEqual([false, false, false]);
  });

  it('its tracks: offered where their themes are, one report for them all, their cells the hover lines’ words', async () => {
    const xray = `${hemeCif().replace(/HEME/g, '1TQN')}_exptl.entry_id 1TQN\n_exptl.method 'X-RAY DIFFRACTION'\n`;
    const { p, structure, assets } = await setup(xray);
    const offered = p.models.sequence.tracksOf(structure).value.map((t) => t.id);
    expect(offered).toEqual(expect.arrayContaining([ValidationTracks.geometry, ValidationTracks.densityFit]));
    expect(offered).not.toContain(ValidationTracks.randomCoilIndex);
    const tracks = [ValidationTracks.geometry, ValidationTracks.densityFit];
    expect((await run(p, 'sequence.set-tracks', { structure, tracks: ['letters', ...tracks] })).ok).toBe(true);
    await p.settle();
    expect(assets.reads.filter((u) => u.endsWith('1tqn_validation.xml'))).toHaveLength(1);
    const data = p.models.scene.structureData(structure)!;
    const loci = { kind: 'element-loci', structure: data, elements: [{ unit: data.units[0], indices: [0, 1] }] };
    const line = lineText(ValidationLabel.line({} as never, { loci: () => loci as never } as never)!);
    expect(trackSays(p, ValidationTracks.geometry, 0)).toBe('rotamer-outlier, clash');
    expect(line).toContain(': rotamer-outlier, clash');
    expect(trackSays(p, ValidationTracks.densityFit, 0)).toEqual({ text: '1.50', note: 'RSRZ' });
    expect(line).toContain('Z-score (1 Residue): 1.50');
    expect((await run(p, 'sequence.add-track', { structure, track: ValidationTracks.randomCoilIndex })).message).toBe(
      'For an NMR entry of the PDB',
    );
  });

  it('v5’s presets where v5 offers them: the density fit for X-ray with a map, the random coil index for NMR', async () => {
    const withMethod = (method: string) =>
      `${hemeCif().replace(/HEME/g, '1TQN')}_exptl.entry_id 1TQN\n_exptl.method '${method}'\n`;
    const applies = async (cif: string) => {
      const { p, structure } = await setup(cif);
      const facts = p.models.presets.facts(structure);
      const out = Object.fromEntries(
        ['ext:rcsb-geometry-quality', 'ext:rcsb-density-fit', 'ext:rcsb-random-coil-index'].map((id) => [
          id.slice(9),
          p.models.presets.get(id)!.applies!(facts) === true,
        ]),
      );
      await p.dispose();
      plugin = undefined;
      return out;
    };
    expect(await applies(withMethod('X-RAY DIFFRACTION'))).toEqual({
      'geometry-quality': true,
      'density-fit': true,
      'random-coil-index': false,
    });
    expect(await applies(withMethod('SOLUTION NMR'))).toEqual({
      'geometry-quality': true,
      'density-fit': false,
      'random-coil-index': true,
    });
  });

  it('the clashes: shown as v5’s preset shows them (one step), selected as v5’s query selects them', async () => {
    const { p, structure } = await setup();
    const steps = p.models.history.steps.value.length;
    const shown = await run(p, RcsbCommandIds.showClashes, { structure });
    expect(shown.ok, shown.message).toBe(true);
    await p.settle();
    expect(p.models.history.steps.value.length).toBe(steps + 1);
    const components = p.models.scene.children(structure, 'components').value;
    const clashes = [...p.models.scene.children(structure).value, ...components].find((n) => n.label === 'Clashes');
    expect(clashes).toBeDefined();
    // again: already shown, no step, no second copy
    const again = await run(p, RcsbCommandIds.showClashes, { structure });
    expect(again.ok, again.message).toBe(true);
    expect(again.message).toMatch(/shown already/);
    await p.settle();
    expect(p.models.history.steps.value.length).toBe(steps + 1);
    const reprs = (ref: string) => p.models.scene.children(ref).value.filter((n) => n.kind === 'representation');
    expect(reprs(clashes!.id)).toHaveLength(2);
    const selected = await run(p, RcsbCommandIds.selectClashes, { structure });
    expect(selected.ok, selected.message).toBe(true);
    // the methionine's five atoms and the heme's two
    expect(p.models.selection.summary.value.count).toMatchObject({ atoms: 7, residues: 2 });
  });

  it('a color-by whose report cannot be read holds nothing', async () => {
    const { p, structure } = await setup(
      undefined,
      recordingAssets(() => undefined),
    );
    const args = { target: 'all', theme: ValidationThemes.geometryQuality };
    expect(await run(p, 'representation.color-by', args)).toMatchObject({ ok: false });
    const { customProperties } = p.models.scene.structureData(structure)!.model;
    expect(customProperties.hasReference(ValidationReportProvider.descriptor)).toBe(false);
  });

  it('the residues with clashes of every model of a structure, from one report', async () => {
    const second = ReportXml.replace(
      /^.*<ModelledSubgroup[^]*<\/ModelledSubgroup>\n/m,
      (all) => all + all.replaceAll('model="1"', 'model="2"'),
    );
    const assets = recordingAssets((url) => (url.endsWith('/1tqn_validation.xml') ? second : undefined));
    const { p, structure } = await setup(withSecondModel(hemeCif().replace(/HEME/g, '1TQN')), assets);
    const { data } = engine.state;
    const byType = (name: string) => [...data.cells.values()].find((c: any) => c.transform.transformer.id === name);
    const model = byType('ms-plugin.model-from-trajectory') as any;
    await data
      .build()
      .to(model.transform.parent)
      .apply(StateTransformer.get('ms-plugin.structure-from-trajectory'))
      .commit();
    await p.settle();
    // the first model's read for a structure of its own
    expect((await run(p, RcsbCommandIds.selectClashes, { structure })).ok).toBe(true);
    expect(p.models.selection.summary.value.count).toMatchObject({ atoms: 7, residues: 2 });
    const { ref } = (byType('ms-plugin.structure-from-trajectory') as any).transform;
    expect(p.models.scene.structureData(ref)!.models).toHaveLength(2);
    const selected = await run(p, RcsbCommandIds.selectClashes, { structure: ref });
    expect(selected.ok, selected.message).toBe(true);
    // both models', beside what is selected of the first structure
    expect(p.models.selection.summary.value.count).toMatchObject({ atoms: 21, residues: 6 });
    expect(assets.reads.filter((u) => u.endsWith('1tqn_validation.xml'))).toHaveLength(1);
  });

  it('v5’s geometry preset: colored by geometry quality, the clashes shown, one step', async () => {
    const { p, structure } = await setup();
    const steps = p.models.history.steps.value.length;
    const r = await run(p, 'structure.apply-preset', { preset: 'ext:rcsb-geometry-quality' });
    expect(r.ok, r.message).toBe(true);
    await p.settle();
    expect(p.models.history.steps.value.length).toBe(steps + 1);
    const nodes = [
      ...p.models.scene.children(structure).value,
      ...p.models.scene.children(structure, 'components').value,
    ];
    expect(nodes.map((n) => n.label)).toContain('Clashes');
    // applied again: the look replaced, the clashes once
    expect((await run(p, 'structure.apply-preset', { preset: 'ext:rcsb-geometry-quality' })).ok).toBe(true);
    await p.settle();
    const all = [
      ...p.models.scene.children(structure).value,
      ...p.models.scene.children(structure, 'components').value,
    ];
    const clashes = [...new Map(all.filter((n) => n.label === 'Clashes').map((n) => [n.id, n])).values()];
    expect(clashes).toHaveLength(1);
    expect(p.models.scene.children(clashes[0].id).value.filter((n) => n.kind === 'representation')).toHaveLength(2);
    // the v5 id still names it
    expect(p.models.presets.get('preset-structure-representation-rcsb-validation-report-geometry-uality')?.id).toBe(
      'ext:rcsb-geometry-quality',
    );
  });

  it('not a PDB entry: the commands say so, nothing read', async () => {
    const { p, structure, assets } = await setup(hemeCif());
    const r = await run(p, RcsbCommandIds.selectClashes, { structure });
    expect(r.ok).toBe(false);
    expect(r.message).toMatch(/no validation report/);
    expect(assets.reads.some((u) => u.includes('validation'))).toBe(false);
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
    const r = await run(p, 'representation.color-by', { target: 'all', theme: ValidationThemes.geometryQuality });
    expect(r.ok).toBe(false);
    expect(r.message).toMatch(/Not served/);
    await p.settle();
    expect(colorThemes()).toEqual(before);
    // no step is left for the failed run
    expect(p.models.history.steps.value.length).toBe(steps);
  });
});
