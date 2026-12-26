/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructExtension, StructPlugin, AssetManagerProvider } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { embeddedSecurityDefaults } from '@molstar/struct-plugin/security/policy';
import { recordingAssets, testStructPlugin, trackSays } from '@molstar/struct-plugin/testing';
import { until } from '@molstar/test-harness/wait';
import { afterEach, describe, expect, it } from 'vitest';
import { QualityAutoPreset } from '../quality-assessment/auto-preset.js';
import { plddtWords } from '../struct/quality.js';
import { ConfidenceTrackId, ModelArchive, type PaeModel, paeModelOf } from '../struct-plugin.js';
import {
  AfdbApi,
  AfdbPae,
  afdbAnswers,
  afdbCif,
  gatedAssets,
  paeAt,
  plddtAt,
  ownPaeCif,
  residuesOf,
  twoModels,
  withoutScore,
} from './struct-fixtures.js';

// Model Archive's Struct* plugin part (the package's `_spec`, Plugin part), lazy, on the default spec: AlphaFold DB is
// a recording port answering in the service's shape (never the network), the app's read policy judging each read.

let plugin: StructPlugin | undefined;
afterEach(async () => {
  await plugin?.dispose();
  plugin = undefined;
});

/** A plugin with `cif` loaded over `assets`; its structure's ref. */
async function setup(
  cif: string,
  assets: AssetManagerProvider = recordingAssets(afdbAnswers(residuesOf())),
  security: object = { host: 'app' },
  more: readonly StructExtension[] = [],
) {
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [ModelArchive, ...more],
    assets,
    config: { security: security as never },
  });
  const r = await plugin.api.data.loadData({ data: cif, format: 'mmcif' }, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  await plugin.settle();
  const structure = plugin.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
  return { p: plugin, structure };
}

type Outcome = { ok: boolean; message?: string; detail?: { code?: string } };
const run = (p: StructPlugin, id: string, args: object, origin = 'person') =>
  p.commands.run(id as never, args as never, { origin } as never) as Promise<Outcome>;
const pae = (p: StructPlugin): PaeModel & { status: { value: Map<string, unknown> } } => paeModelOf(p.models) as never;
const state = (p: StructPlugin) => p.extensions.list.value.find((e) => e.id === 'model-archive')?.state;
/** A turn of the event loop: every promise reaction queued so far has run (for what is asserted never to happen). */
const turn = () => new Promise((r) => setTimeout(r, 0));

/** The engine, for the tests only. */
let engine: any;
const Probe: StructExtension = {
  id: 'test-engine-probe',
  title: 'The engine, for the test',
  engineHook(ctx) {
    engine = ctx.engine;
  },
};

/** 1TQN's shape: an experimental entry, no PAE and no AlphaFold DB id. */
const experimentalCif = () => afdbCif('P69905').replace(/AF-P69905-F1/g, '1TQN');

describe('model archive (Struct* plugin part)', () => {
  it('is lazy: its commands and the confidence track listed from the stub, loaded by the first run', async () => {
    // no confidence score: nothing of the extension needed at load
    const { p, structure } = await setup(experimentalCifNoScore());
    expect(state(p)).toBe('stub');
    expect(p.commands.get('pae.fetch' as never)).toBeDefined();
    expect(p.models.sequence.tracks.map((t) => t.id)).toContain(ConfidenceTrackId);
    expect(paeModelOf(p.models)).toBeUndefined();
    expect((await run(p, 'pae.fetch', { structure })).ok).toBe(false);
    expect(state(p)).toBe('loaded');
  });

  it('an AlphaFold model: can fetch, fetched through the asset manager once, the matrix over its residues', async () => {
    const assets = recordingAssets(afdbAnswers(residuesOf()));
    const { p, structure } = await setup(afdbCif(), assets);
    await p.extensions.load('model-archive');
    expect(pae(p).applies(structure).value).toBe(true);
    expect(pae(p).structures.value).toEqual([structure]);
    expect(pae(p).row(structure).value).toEqual({
      has: false,
      service: 'AlphaFold DB',
      id: 'AF-P69905-F1',
      host: 'alphafold.ebi.ac.uk',
      fetching: false,
    });
    const steps = p.models.history.steps.value.length;
    const r = await run(p, 'pae.fetch', { structure });
    expect(r).toMatchObject({ ok: true });
    expect(r.message).toContain('from AlphaFold DB: 6 × 6 residues');
    // a read, no step
    expect(p.models.history.steps.value.length).toBe(steps);
    expect(assets.reads).toEqual([AfdbApi(), AfdbPae()]);
    expect(pae(p).row(structure).value).toMatchObject({ has: true, size: { residues: 6, chains: 1 } });
    const m = pae(p).matrix(structure)!;
    expect(m.size).toBe(6);
    expect(m.values[1 * 6 + 4]).toBe(paeAt(1, 4));
    expect(m.residues[0]).toMatchObject({ chain: 'A', seq: 1 });
    expect(Array.from(m.plddt!)).toEqual([0, 1, 2, 3, 4, 5].map(plddtAt));
    // asked again: no read
    expect((await run(p, 'pae.fetch', { structure })).message).toContain('has a PAE already');
    expect(assets.reads).toHaveLength(2);
  });

  it('a structure without a PAE (1TQN): does not apply, a fetch says why, nothing read', async () => {
    const assets = recordingAssets(afdbAnswers(residuesOf()));
    const { p, structure } = await setup(experimentalCif(), assets);
    await p.extensions.load('model-archive');
    expect(pae(p).applies(structure).value).toBe(false);
    expect(pae(p).structures.value).toEqual([]);
    const r = await run(p, 'pae.fetch', { structure });
    expect(r).toMatchObject({ ok: false, detail: { code: 'struct.properties.not-applicable' } });
    expect((await run(p, 'pae.show', {})).ok).toBe(false);
    expect(assets.reads).toEqual([]);
  });

  it('a fetch AlphaFold DB does not answer fails naming it; the row keeps the offer with the failure', async () => {
    const { p, structure } = await setup(
      afdbCif(),
      recordingAssets(() => undefined),
    );
    const r = await run(p, 'pae.fetch', { structure });
    expect(r).toMatchObject({ ok: false, detail: { code: 'struct.properties.failed' } });
    expect(r.message).toBe('Could not fetch the PAE of AF-P69905-F1: AlphaFold DB did not answer.');
    expect(pae(p).row(structure).value).toMatchObject({
      has: false,
      service: 'AlphaFold DB',
      fetching: false,
      error: 'Could not fetch the PAE of AF-P69905-F1: AlphaFold DB did not answer.',
    });
    expect(pae(p).applies(structure).value).toBe(true);
  });

  it('a PAE that does not fit the model is refused with the sizes', async () => {
    const { p, structure } = await setup(afdbCif(), recordingAssets(afdbAnswers(9)));
    const r = await run(p, 'pae.fetch', { structure });
    expect(r.ok).toBe(false);
    expect(r.message).toContain('the PAE has 9 residues, the model 6 polymer residues');
  });

  it('a result landing after its structure was removed is dropped, and leaves no status for it', async () => {
    const assets = gatedAssets(afdbAnswers(residuesOf()));
    const { p, structure } = await setup(afdbCif(), assets);
    await p.extensions.load('model-archive');
    const a = run(p, 'pae.fetch', { structure });
    const b = run(p, 'pae.fetch', { structure });
    await assets.reached();
    expect(pae(p).row(structure).value.fetching).toBe(true);
    // one read in flight, the second ask joined to it
    expect(assets.reads).toEqual([AfdbApi()]);
    expect((await run(p, 'structure.remove', { structure })).ok).toBe(true);
    assets.release();
    expect(await a).toMatchObject({ ok: false, detail: { code: 'struct.scene.not-found' } });
    expect((await b).ok).toBe(false);
    expect(pae(p).status.value.has(structure)).toBe(false);
    expect(pae(p).matrix(structure)).toBeUndefined();
  });

  it('an embedding listing other hosts: a file or a link fetches nothing (refused, nothing read); a person may', async () => {
    const assets = recordingAssets(afdbAnswers(residuesOf()));
    const embedded = embeddedSecurityDefaults({ hosts: ['example.org'] });
    const { p, structure } = await setup(afdbCif(), assets, { host: 'embedded', embedded });
    for (const origin of ['file', 'link']) {
      expect((await run(p, 'pae.fetch', { structure }, origin)).ok).toBe(false);
    }
    expect(assets.reads).toEqual([]);
    expect(pae(p).row(structure).value.refused).toBeUndefined();
    expect((await run(p, 'pae.fetch', { structure })).ok).toBe(true);
  });

  it("a policy refusing AlphaFold DB for the person: the row's offer carries the reason before any press", async () => {
    const listed = embeddedSecurityDefaults({ hosts: ['example.org'] });
    const embedded = { ...embeddedSecurityDefaults(), person: listed.file };
    const assets = recordingAssets(afdbAnswers(residuesOf()));
    const { p, structure } = await setup(afdbCif(), assets, { host: 'embedded', embedded });
    await p.extensions.load('model-archive');
    expect(pae(p).row(structure).value.refused).toContain('alphafold.ebi.ac.uk');
    expect((await run(p, 'pae.fetch', { structure })).ok).toBe(false);
    expect(assets.reads).toEqual([]);
  });

  it('pae.show fetches first and records the ask; pae.set-strips switches the strips (no step)', async () => {
    const { p, structure } = await setup(afdbCif());
    expect((await run(p, 'pae.show', { target: 'A:3' })).ok).toBe(true);
    expect(pae(p).row(structure).value.has).toBe(true);
    // the target's residue: its index in the matrix (the pane's cursor)
    expect(pae(p).shown.value).toMatchObject({ structure, target: 'A:3', residue: 2, asked: 1 });
    const steps = p.models.history.steps.value.length;
    expect(pae(p).strips.value).toBe(true);
    expect((await run(p, 'pae.set-strips', { on: false })).ok).toBe(true);
    expect(pae(p).strips.value).toBe(false);
    expect(p.models.history.steps.value.length).toBe(steps);
  });

  it('the confidence track: a band command showing it loads the extension, its layer the residues by band', async () => {
    const { p, structure } = await setup(afdbCif());
    expect((await run(p, 'sequence.add-track', { structure, track: ConfidenceTrackId })).ok).toBe(true);
    expect(state(p)).toBe('loaded');
    await p.settle();
    // the band, the lens and the hover line say one score in one way: 95 is Very high, on an edge the lower band
    expect([0, 1, 2, 3].map((i) => trackSays(p, ConfidenceTrackId, i))).toEqual(
      [0, 1, 2, 3].map((i) => {
        const { value, band } = plddtWords(plddtAt(i));
        return { text: value, note: band.toLowerCase() };
      }),
    );
    expect(trackSays(p, ConfidenceTrackId, 0)).toEqual({ text: '95.0', note: 'very high' });
  });

  it('the quality themes, the property and the automatic preset: registered with the engine hook, gone on disposal', async () => {
    const { p } = await setup(afdbCif(), undefined, { host: 'app' }, [Probe]);
    const themes = engine.representation.structure.themes.colorThemeRegistry;
    await p.extensions.load('model-archive');
    expect(themes.has('plddt-confidence')).toBe(true);
    expect(themes.has('qmean-score')).toBe(true);
    expect(engine.customModelProperties.get('ma_quality_assessment')).toBeDefined();
    expect(engine.builders.structure.representation.hasPreset({ id: QualityAutoPreset.id })).toBe(true);
    // v5's options kept (the package's `_spec`, v5's options): each theme's metric choice, the property not auto-attached
    const structure = p.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
    const data = { structure: p.models.scene.structureData(structure) };
    expect(Object.keys(themes.get('plddt-confidence').getParams(data))).toContain('metricId');
    expect(Object.keys(themes.get('qmean-score').getParams(data))).toContain('metricId');
    const autoAttach = engine.customModelProperties.getParams(data.structure!.model).autoAttach.defaultValue;
    expect(autoAttach).not.toContain('ma_quality_assessment');
    await p.dispose();
    plugin = undefined;
    expect(themes.has('plddt-confidence')).toBe(false);
  });
});

describe('model archive: the stub lists what the start knows (v5 fidelity, L1, L2)', () => {
  /** The structure's representations' color themes (the engine's cells). */
  const colorThemes = () =>
    [...engine.state.data.cells.values()]
      .filter((c: { transform: { transformer: { id: string } } }) =>
        c.transform.transformer.id.endsWith('structure-representation-3d'),
      )
      .map((c: { transform: { params: { colorTheme: { name: string } } } }) => c.transform.params.colorTheme.name);

  it('an AlphaFold model loads colored by pLDDT: the automatic preset loads the extension for its theme', async () => {
    const { p } = await setup(afdbCif(), undefined, { host: 'app' }, [Probe]);
    await p.settle();
    expect(state(p)).toBe('loaded');
    expect(colorThemes().length).toBeGreaterThan(0);
    expect(new Set(colorThemes())).toEqual(new Set(['plddt-confidence']));
  });

  it('the themes in the catalog and v5 presets in the preset list before it loads', async () => {
    plugin = await testStructPlugin({
      features: DefaultStructPluginSpec().features,
      replace: true,
      extensions: [ModelArchive],
      config: { security: { host: 'app' } },
    });
    expect(state(plugin)).toBe('stub');
    const themes = plugin.models.themes.catalog.value.map((t) => t.name);
    expect(themes).toEqual(expect.arrayContaining(['plddt-confidence', 'qmean-score']));
    const presets = plugin.models.presets.catalog.value.map((x) => x.id);
    expect(presets).toEqual(expect.arrayContaining(['ext:model-archive-plddt', 'ext:model-archive-qmean']));
    // both rows in the command menu's Preset group (its key takes no dots), the earlier ids resolved, never listed
    for (const id of ['ext:model-archive-plddt', 'ext:model-archive-qmean'])
      expect(plugin.commands.get(`structure.apply-preset.${id}`)).toBeDefined();
    expect(plugin.models.presets.get('model-archive.preset.plddt')?.id).toBe('ext:model-archive-plddt');
    expect(presets).not.toContain('model-archive.preset.qmean');
    expect(state(plugin)).toBe('stub');
  });

  it("the band shows the confidence track by default for a model with a confidence score, 1TQN's shape none", async () => {
    const { p, structure } = await setup(afdbCif());
    expect(p.models.sequence.band(structure).tracks).toContain(ConfidenceTrackId);
    await plugin!.dispose();
    const r = await setup(experimentalCifNoScore());
    expect(r.p.models.sequence.band(r.structure).tracks).not.toContain(ConfidenceTrackId);
  });

  it('"Confident pLDDT" (v5\'s query) selects the residues above 70; the hover line says the pLDDT', async () => {
    const { p, structure } = await setup(afdbCif());
    await p.extensions.load('model-archive');
    const r = p.targets.resolve({ structures: [structure], select: { keyword: 'confident-plddt' } });
    // the fixture's bands: 95, 80, 60, 40 again: residues 1, 2, 5, 6
    expect(r.byStructure.get(structure)?.count.residues).toBe(4);
    // the hover line (v5's showTooltip, on): the loaded part's provider under the stub's id
    const { QualityLabel } = await import('../struct/quality.js');
    expect(ModelArchive.stub.labels?.map((l) => l.id)).toEqual([QualityLabel.id]);
    const target = { structures: [structure], select: { address: 'A:1' } };
    const loci = p.targets.resolveLoci(target).loci.get(structure);
    const line = QualityLabel.line(p.targets.resolve(target), {
      numbering: 'auth',
      surface: 'canvas',
      loci: () => loci,
    });
    expect(line?.text).toBe('pLDDT: 95.0 <small>(Very high)</small>');
    // through the registry: the stub's label reads the loaded part's line
    await run(p, 'hover.set', { target, surface: 'sequence' });
    const lines = (p.models.hover.current.value?.lines ?? []).map((l) => l.text);
    expect(lines.join(' | ')).toContain('pLDDT: 95.0');
  });
});

/** An experimental entry with no confidence score. */
function experimentalCifNoScore() {
  return withoutScore(afdbCif().replace(/AF-P69905-F1/g, '1TQN'));
}

describe('model archive: the model across replacements, aborts and scopes (review 1, 2, 3, 7, 9, 10)', () => {
  const rowOf = (p: StructPlugin, s: string) => pae(p).row(s).value;

  it('a frame switch keeps the ref with another model: its PAE fetched again is another matrix of the same size', async () => {
    let answers = 0;
    const assets = recordingAssets((url) => {
      if (url === AfdbApi()) return afdbAnswers(residuesOf())(url);
      if (url !== AfdbPae()) return undefined;
      answers++;
      const json = JSON.parse(afdbAnswers(residuesOf())(url)!);
      if (answers > 1)
        json[0].predicted_aligned_error = json[0].predicted_aligned_error.map((r: number[]) => r.map((v) => v * 2));
      return JSON.stringify(json);
    });
    const { p, structure } = await setup(twoModels(afdbCif()), assets);
    expect((await run(p, 'pae.fetch', { structure })).ok).toBe(true);
    const first = rowOf(p, structure).matrix;
    expect(pae(p).matrix(structure)!.values[1]).toBe(paeAt(0, 1));
    expect((await run(p, 'trajectory.set-frame', { structure, frame: 1 })).ok).toBe(true);
    await p.settle();
    // the new model has none yet: no error, nothing fetching, not the old matrix
    expect(rowOf(p, structure)).toMatchObject({ has: false, fetching: false });
    expect(rowOf(p, structure).error).toBeUndefined();
    expect((await run(p, 'pae.fetch', { structure })).ok).toBe(true);
    const second = rowOf(p, structure);
    expect(second.size).toEqual({ residues: 6, chains: 1 });
    expect(second.matrix).not.toBe(first);
    expect(pae(p).matrix(structure)!.values[1]).toBe(2 * paeAt(0, 1));
  });

  it("one caller's abort is its own: the other's fetch completes from the one read; all gone, the read stops with no error", async () => {
    const assets = gatedAssets(afdbAnswers(residuesOf()));
    const { p, structure } = await setup(afdbCif(), assets);
    await p.extensions.load('model-archive');
    const gone = new AbortController();
    const a = p.commands.run('pae.fetch' as never, { structure } as never, { signal: gone.signal } as never);
    const b = run(p, 'pae.fetch', { structure });
    await assets.reached();
    gone.abort();
    expect((await a).ok).toBe(false);
    assets.release();
    expect((await b).ok).toBe(true);
    expect(assets.reads.filter((u) => u === AfdbApi())).toHaveLength(1);
    expect(rowOf(p, structure)).toMatchObject({ has: true, fetching: false });

    // all callers gone: the read is aborted, no failure kept
    await plugin!.dispose();
    const late = gatedAssets(afdbAnswers(residuesOf()));
    const r = await setup(afdbCif(), late);
    await r.p.extensions.load('model-archive');
    const c = new AbortController();
    const x = r.p.commands.run(
      'pae.fetch' as never,
      { structure: r.structure } as never,
      { signal: c.signal } as never,
    );
    await late.reached();
    c.abort();
    expect((await x).ok).toBe(false);
    late.release();
    // the aborted read ends: the plugin has no work left; only then is "no failure kept" asserted
    await r.p.settle();
    expect(rowOf(r.p, r.structure)).toMatchObject({ has: false, fetching: false });
    expect(rowOf(r.p, r.structure).error).toBeUndefined();
  });

  it('removed while fetching, then restored by Undo: the count never goes below 0, a new fetch is busy and lands', async () => {
    const assets = gatedAssets(afdbAnswers(residuesOf()));
    const { p, structure } = await setup(afdbCif(), assets);
    await p.extensions.load('model-archive');
    const a = run(p, 'pae.fetch', { structure });
    await assets.reached();
    expect((await run(p, 'structure.remove', { structure })).ok).toBe(true);
    // the plugin's settle would wait for the gated read: released first
    const undone = run(p, 'history.undo', {});
    await until(() => p.commands.runs.value.some((r) => r.status === 'running'));
    assets.release();
    expect((await undone).ok).toBe(true);
    await a;
    await p.settle();
    const status = pae(p).status.value.get(structure) as { fetching: number } | undefined;
    expect(status?.fetching ?? 0).toBe(0);
    const b = run(p, 'pae.fetch', { structure });
    await until(() => expect(rowOf(p, structure).fetching || rowOf(p, structure).has).toBe(true));
    expect((await b).ok).toBe(true);
    expect(rowOf(p, structure)).toMatchObject({ has: true, fetching: false });
  });

  it("a narrower scope's refusal does not fail the person's ask: each scope reads on its own", async () => {
    const assets = gatedAssets(afdbAnswers(residuesOf()));
    const embedded = embeddedSecurityDefaults({ hosts: ['example.org'] });
    const { p, structure } = await setup(afdbCif(), assets, { host: 'embedded', embedded });
    await p.extensions.load('model-archive');
    const scoped = p.commands.run(
      'pae.fetch' as never,
      { structure } as never,
      {
        scope: { origin: 'url' },
      } as never,
    ) as Promise<{ ok: boolean }>;
    const person = run(p, 'pae.fetch', { structure });
    await assets.reached();
    assets.release();
    expect((await scoped).ok).toBe(false);
    expect((await person).ok).toBe(true);
  });

  it("a ModelCIF's own PAE metrics: listed when several, the first shown; pae.show { metric } shows another", async () => {
    const { p, structure } = await setup(ownPaeCif());
    await p.extensions.load('model-archive');
    const row = rowOf(p, structure);
    expect(row).toMatchObject({ has: true, metric: 3 });
    expect(row.metrics?.map((m) => m.name)).toEqual(['PAE', 'PAE rerun']);
    expect(pae(p).matrix(structure)!.values[1]).toBe(paeAt(0, 1));
    expect((await run(p, 'pae.show', { structure, metric: 4 })).ok).toBe(true);
    expect(rowOf(p, structure).metric).toBe(4);
    expect(rowOf(p, structure).matrix).not.toBe(row.matrix);
    expect(pae(p).matrix(structure)!.values[1]).toBe(2 * paeAt(0, 1));
    expect((await run(p, 'pae.show', { structure, metric: 9 })).ok).toBe(false);
  });

  it('the host a fetch contacts: AlphaFold DB, or the associated file named by the model (its own address)', async () => {
    const { modelCif } = await import('./associated-fixture.js');
    const { p, structure } = await setup(modelCif({ kind: 'cif', url: 'https://files.example.org/ma/pae.cif' }));
    await p.extensions.load('model-archive');
    expect(rowOf(p, structure)).toMatchObject({ service: 'Model Archive', host: 'files.example.org' });
  });

  it('undo of the quality preset and of a theme with the extension loaded', async () => {
    const { p, structure } = await setup(afdbCif());
    await p.settle();
    const steps = p.models.history.steps.value.length;
    const applied = await run(p, 'structure.apply-preset', {
      target: { structures: [structure], select: { all: true } },
      // the id a slice-3 session recorded: its alias still applies (and is recorded as asked)
      preset: 'model-archive.preset.qmean',
      mode: 'replace',
    });
    expect(applied.message).toBeDefined();
    expect(applied.ok).toBe(true);
    expect(p.models.history.steps.value.length).toBe(steps + 1);
    expect((await run(p, 'history.undo', {})).ok).toBe(true);
    // a theme step: by chain, then back to pLDDT with the extension's theme, each undone
    for (const theme of ['chain-id', 'plddt-confidence']) {
      const r = await run(p, 'representation.color-by', { target: 'all', theme });
      expect(r.message).toBeDefined();
      expect(r.ok).toBe(true);
    }
    expect(p.models.history.steps.value.length).toBe(steps + 2);
    expect((await run(p, 'history.undo', {})).ok).toBe(true);
    expect((await run(p, 'history.undo', {})).ok).toBe(true);
    expect(p.models.history.steps.value.length).toBe(steps);
  });
});

describe('the PAE commands as listed (plugin › Commands, Priority and aliases)', () => {
  it('found by "pae", described, and suggested while a predicted model is loaded: the stub’s, then the loaded part’s', async () => {
    plugin = await testStructPlugin({
      features: DefaultStructPluginSpec().features,
      replace: true,
      extensions: [ModelArchive],
      assets: recordingAssets(afdbAnswers(residuesOf())),
    });
    const p = plugin;
    const ids = (text: string) => p.commands.query(text).matches.map((m) => m.command.id);
    // before it loads: the stub's listing
    expect(p.extensions.list.value.find((e) => e.id === 'model-archive')?.state).not.toBe('loaded');
    expect(ids('pae')).toEqual(expect.arrayContaining(['pae.fetch', 'pae.show']));
    expect(p.commands.get('pae.show')?.description).toContain('PAE');
    expect(p.commands.query('').suggested.map((m) => m.command.id)).not.toContain('pae.show');
    const r = await p.api.data.loadData({ data: afdbCif(), format: 'mmcif' }, { origin: 'host' });
    if (!r.ok) throw new Error(r.message);
    await p.settle();
    expect(p.commands.query('').suggested.map((m) => m.command.id)).toContain('pae.show');
    // a one-word alias and more words never takes over a command the whole text names (ui commands §4.3)
    for (const [text, top] of [
      ['fetch pae', 'pae.fetch'],
      ['pae strips', 'pae.set-strips'],
      ['confidence strips', 'pae.set-strips'],
    ] as const) {
      const q = p.commands.query(text);
      expect(q.direct, text).toBeUndefined();
      expect(q.matches[0]?.command.id, text).toBe(top);
    }
    // loaded: the same listing
    await p.extensions.load('model-archive');
    expect(ids('pae')).toEqual(expect.arrayContaining(['pae.fetch', 'pae.show']));
    expect(p.commands.query('').suggested.map((m) => m.command.id)).toContain('pae.show');
  });
});
