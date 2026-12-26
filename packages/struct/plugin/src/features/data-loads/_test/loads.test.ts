/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { StructCommand } from '../../../commands/types.js';
import type { StructPluginConfigPatch } from '../../../config.js';
import { lazyChunk } from '../../../load/made.js';
import { parsedBy, type LoadContext } from '../../../load/pipeline.js';
import type { LoadFilesResult, LoadResult, RegisteredFormat, StructFormat } from '../../../load/types.js';
import type { StructPlugin, StructPluginInternals } from '../../../plugin.js';
import { Asset, HttpStatusError } from '@molstar/core/util/assets';
import { testSecurityDefaults } from '../../../security/policy.js';
import type { StructFeature } from '../../../spec.js';
import { recordingAssets, testStructPlugin } from '../../../testing.js';

const Examples = new URL('../../../../../../../data/examples/', import.meta.url);
const bytes = (name: string) => new Uint8Array(readFileSync(new URL(name, Examples)));
const text = (name: string) => readFileSync(new URL(name, Examples), 'utf8');

/** The PDB's entries read from the fixtures (`<id>_updated.cif`), never the network. */
const Entries: StructPluginConfigPatch = {
  data: {
    entries: {
      pdb: { label: 'PDB', url: 'fixture:{id_lower}_updated.cif', format: 'mmcif', binary: false },
      plain: { label: 'Plain', url: 'fixture:{id_lower}.cif', format: 'mmcif', binary: false },
    },
  },
};

let p: StructPlugin | undefined;
afterEach(async () => {
  await p?.dispose();
  p = undefined;
});

async function make(o: { features?: StructFeature[]; config?: StructPluginConfigPatch } = {}) {
  p = await testStructPlugin({
    fixtures: ['1cbs_updated.cif', '1grm_updated.cif', '1crn.cif'],
    config: { ...Entries, ...o.config },
    ...(o.features ? { features: o.features } : {}),
  });
  return p;
}

async function ok<T>(r: Promise<{ ok: boolean; value?: unknown; message?: string; detail?: unknown }>) {
  const out = await r;
  if (!out.ok) throw new Error(`${out.message} ${JSON.stringify(out.detail)}`);
  return out as { ok: true; value: T; result: { changed?: boolean; message?: string } };
}

const structures = (q: StructPlugin) => q.models.scene.resolveStructures().refs;

/**
 * Each structure's chain up to its model, as transformer names: v5's hierarchy (plugin › Loading › Hierarchy) is the model,
 * its properties node, the structure, its properties node; with whether the model's properties node is collapsed.
 */
function chainOf(q: StructPlugin, ref: string) {
  const tree = (q as StructPluginInternals).host.engine.state.data.tree;
  const names: string[] = [];
  let collapsed: boolean | undefined;
  let t = tree.transforms.get(ref);
  const below = [...tree.children.get(ref).values()].map((c) => tree.transforms.get(c).transformer.definition.name);
  while (t && t.transformer.definition.name !== 'model-from-trajectory') {
    names.unshift(t.transformer.definition.name);
    if (t.transformer.definition.name === 'custom-model-properties') collapsed = !!t.state?.isCollapsed;
    t = tree.transforms.get(t.parent);
  }
  return { names: ['model-from-trajectory', ...names], below, collapsed };
}

describe("v5's properties nodes in every load", () => {
  it("default, model and all-models: the model's and the structure's (all-models collapses the model's)", async () => {
    const q = await make();
    const v5 = ['model-from-trajectory', 'custom-model-properties', 'structure-from-model'];
    for (const hierarchy of ['default', 'model', 'all-models'] as const) {
      const r = await ok<LoadResult>(
        q.api.data.loadData({ data: text('1grm_updated.cif'), format: 'mmcif', hierarchy, copy: true } as never),
      );
      expect(r.value.structures.length).toBeGreaterThan(0);
      for (const s of r.value.structures) {
        const c = chainOf(q, s);
        expect(c.names, hierarchy).toEqual(v5);
        // what hangs from the structure hangs from its properties node
        expect(c.below, hierarchy).toEqual(['custom-structure-properties']);
        expect(c.collapsed, hierarchy).toBe(hierarchy === 'all-models');
      }
    }
  });
});

describe('formats', () => {
  it('PDB and GRO are the minimal composition’s: listed and loaded without the trajectory feature', async () => {
    const q = await make();
    const ids = q.models.formats.value.map((f) => f.id.toLowerCase());
    expect(ids).toEqual(expect.arrayContaining(['pdb', 'gro']));
    expect(ids).not.toContain('dcd');
    const r = await ok<LoadResult>(q.api.data.loadData({ data: text('1crn.gro'), format: 'gro' }));
    expect(r.value.structures).toHaveLength(1);
  });
});

describe('data.load-entry', () => {
  it('EC-53: ids in one text, by commas or spaces; one under 4 characters dropped unless numeric; one step for all', async () => {
    const q = await make();
    const r = await ok<LoadResult>(q.api.data.loadEntry({ ids: '1cbs, 1grm ab' }));
    await q.settle();
    expect(r.value.structures).toHaveLength(2);
    expect(r.value.skipped).toEqual([{ what: 'ab', reason: 'shorter than 4 characters' }]);
    // what was left out is said, not only returned; alone, it is not "loaded already"
    expect(r.result.message).toMatch(/^Loaded 1CBS, 1GRM.*; 'ab' left out: shorter than 4 characters$/);
    expect((await q.api.data.loadEntry({ ids: 'ab' })).message).toBe(
      "Nothing loaded: 'ab' is shorter than 4 characters",
    );
    expect(r.value.made.map((m) => m.kind)).toContain('representation');
    expect(structures(q)).toHaveLength(2);
    expect(q.models.history.steps.value).toHaveLength(1);
  });

  it('one entry named twice, in either form, loads once, and is named as the scene names it', async () => {
    const q = await make();
    const r = await ok<LoadResult>(q.api.data.loadEntry({ ids: 'pdb_00001cbs, 1cbs 1CBS' }));
    expect(structures(q)).toHaveLength(1);
    expect(r.value.skipped).toEqual([
      { what: '1cbs', reason: 'the same entry as pdb_00001cbs' },
      { what: '1CBS', reason: 'the same entry as pdb_00001cbs' },
    ]);
    expect(r.result.message).toBe('Loaded 1CBS');
    expect(q.models.history.steps.value.map((s) => s.label)).toEqual([expect.stringMatching(/\b1CBS$/)]);
  });

  it('a PDB entry its server does not have: where else it may be, and PDB-IHM a click away; nothing asked unsaid', async () => {
    const assets = recordingAssets((url) => {
      throw new HttpStatusError(404, url);
    });
    p = await testStructPlugin({ assets, config: { security: { host: 'app' } } });
    const log = () => (p as StructPluginInternals).log.entries.value.at(-1);
    const r = await p.api.data.loadEntry({ ids: 'pdb_00008zzc', variant: 'updated' });
    expect(r.message).toBe(
      "8ZZC is not at PDBe. Try RCSB PDB: { provider: 'rcsb' }. Integrative structures are at PDB-IHM: { source: 'pdb-ihm' }. Or there is no such entry.",
    );
    expect(r).toMatchObject({ ok: false, detail: { code: 'struct.data.entry-not-found' } });
    expect(assets.reads).toHaveLength(1);
    expect(log()?.action).toEqual({
      label: 'Load from PDB-IHM',
      command: 'data.load-entry',
      params: { source: 'pdb-ihm', ids: ['8zzc'] },
    });
    // the other server names the first; another source's failure is its own
    expect((await p.api.data.loadEntry({ ids: '8zzc', provider: 'rcsb' })).message).toMatch(
      /^8ZZC is not at RCSB PDB\. Try PDBe:/,
    );
    const ihm = await p.api.data.loadEntry({ ids: '8zzc', source: 'pdb-ihm' });
    expect(ihm).toMatchObject({ detail: { code: 'struct.data.load-failed' } });
    expect(log()?.action?.label).toBe('Retry');
  });

  it('EC-50: an entry loaded already is said, nothing loads, no step; `copy: true` loads it again', async () => {
    const q = await make();
    await ok(q.api.data.loadEntry({ ids: ['1cbs'] }));
    const again = await ok<LoadResult>(q.api.data.loadEntry({ ids: ['1cbs'] }));
    expect(again.result.changed).toBe(false);
    expect(again.value.skipped).toMatchObject([{ what: '1cbs', reason: 'loaded already' }]);
    expect(again.result.message).toBe('1cbs is loaded already');
    expect(q.models.history.steps.value).toHaveLength(1);
    await ok(q.api.data.loadEntry({ ids: ['1cbs'], copy: true }));
    await q.settle();
    expect(structures(q)).toHaveLength(2);
    expect(q.models.history.steps.value).toHaveLength(2);
  });

  it('a source the config lacks is refused naming the known; the provider and assembly are options', async () => {
    const q = await make();
    const r = await q.api.data.loadEntry({ ids: '1cbs', source: 'nowhere' });
    expect(r.ok).toBe(false);
    if (!r.ok) expect(r).toMatchObject({ code: 'invalid', detail: { code: 'struct.data.unknown-source' } });
    const one = await ok<LoadResult>(q.api.data.loadEntry({ ids: '1crn', source: 'plain', hierarchy: 'model' }));
    expect(one.value.structures).toHaveLength(1);
  });

  it('a load that names no hierarchy takes `config.presets.defaultHierarchy`', async () => {
    const q = await make({ config: { presets: { defaultHierarchy: 'all-models' } } });
    const all = await ok<LoadResult>(q.api.data.loadEntry({ ids: '1grm' }));
    expect(all.value.structures.length).toBeGreaterThan(1);
    await q.dispose();
    // one the loads do not build: refused as when named
    const other = await make({ config: { presets: { defaultHierarchy: 'crystal-contacts' } } });
    const r = await other.api.data.loadEntry({ ids: '1cbs' });
    expect(r.ok).toBe(false);
    if (!r.ok) expect(r.detail).toMatchObject({ code: 'struct.data.no-hierarchy' });
  });

  it('a hierarchy preset the loads do not build fails, the checkpoint restored (EC-51)', async () => {
    const q = await make();
    const r = await q.api.data.loadEntry({ ids: '1cbs', hierarchy: 'crystal-contacts' });
    expect(r.ok).toBe(false);
    if (!r.ok) expect(r.detail).toMatchObject({ code: 'struct.data.no-hierarchy' });
    await q.settle();
    expect((q as StructPluginInternals).host.engine.state.data.cells.size).toBe(1);
    expect(q.models.history.steps.value).toHaveLength(0);
  });
});

describe("data.download: v5's Download, the data node only", () => {
  it('reads through the read policy with its run’s origin; one step, a data node, no scene node, undone', async () => {
    const security = { test: { ...testSecurityDefaults({ hosts: ['files.test'] }), url: testSecurityDefaults().url } };
    const q = await make({ config: { security } });
    const cells = () => (q as StructPluginInternals).host.engine.state.data.cells;
    const url = 'https://files.test/data/1crn.cif';
    const refused = await q.api.data.download({ url }, { origin: 'url' });
    expect(refused).toMatchObject({ ok: false, detail: { code: 'struct.security.location-refused' } });
    expect(cells().size).toBe(1);
    expect(q.models.history.steps.value).toHaveLength(0);
    const r = await ok<{ ref: string } & LoadResult>(q.api.data.download({ url, label: 'raw' }));
    expect(r.value.made).toEqual([]);
    expect(r.result).toMatchObject({ changed: true, message: 'Downloaded raw' });
    const cell = cells().get(r.value.ref)!;
    expect(cell.transform.transformer.id).toBe('ms-plugin.download');
    expect(cell.obj?.label).toBe('raw');
    expect(cell.obj?.type.name).toBe('Response Data');
    expect(structures(q)).toEqual([]);
    expect(q.models.history.steps.value).toHaveLength(1);
    await q.commands.run('history.undo', {});
    expect(cells().has(r.value.ref)).toBe(false);
    // a bare data node is not a load of its URL (EC-50): the URL loads as a structure
    await ok(q.api.data.download({ url }));
    const loaded = await ok<LoadResult>(q.api.data.loadUrl({ url }));
    expect(loaded.value.structures).toHaveLength(1);
    // no URL: the source refused naming it
    const none = await q.api.data.download({ url: '' });
    expect(none).toMatchObject({ ok: false, detail: { code: 'struct.data.source' } });
  });
});

describe('a URL read is bounded by the read policy, in the asset manager every load reads through', () => {
  it("`data.download` and `data.load-url` past the policy's maxBytes are refused, nothing made", async () => {
    const base = testSecurityDefaults({ hosts: ['files.test'] });
    const small = { ...base.person, maxBytes: 100 };
    const q = await make({ config: { security: { test: { ...base, person: small } } } });
    const url = 'https://files.test/data/1crn.cif';
    for (const r of [await q.api.data.download({ url }), await q.api.data.loadUrl({ url })]) {
      // the manager stopped the read at its bound (the same URL loads under the default 1 GB: the tests above)
      expect(r.ok).toBe(false);
    }
    expect((q as StructPluginInternals).host.engine.state.data.cells.size).toBe(1);
    expect(q.models.history.steps.value).toHaveLength(0);
  });

  it('a read past the bound says so: the limit and the size, not that nothing was read', async () => {
    const base = testSecurityDefaults({ hosts: ['files.test'] });
    const q = await make({ config: { security: { test: { ...base, person: { ...base.person, maxBytes: 100 } } } } });
    const url = 'https://files.test/data/1crn.cif';
    for (const r of [await q.api.data.download({ url }), await q.api.data.loadUrl({ url })]) {
      expect(r.ok).toBe(false);
      if (r.ok) continue;
      // the limit in words, by its own code: not "The load failed: nothing was read"
      expect(r.message).toMatch(/larger than the 100 bytes this viewer reads/);
      expect(r.message).not.toMatch(/nothing was read/);
      expect(r.detail).toMatchObject({ code: 'struct.security.bound-exceeded' });
    }
  });
});

describe('a failed load says what was asked for and why', () => {
  it('an entry its id, a URL its file, the reason the read gave; nothing left in the tree', async () => {
    const q = await make();
    const why = /fixture/i;
    for (const [r, what] of [
      [await q.api.data.loadEntry({ ids: '9xyz' }), '9xyz'],
      [await q.api.data.loadUrl({ url: 'fixture:missing.cif' }), 'missing.cif: '],
      [await q.api.data.download({ url: 'fixture:missing.cif' }), 'missing.cif: '],
    ] as const) {
      if (r.ok) throw new Error('loaded');
      expect(r.message).toContain(what);
      expect(r.message).toMatch(why);
      expect(r.message).not.toMatch(/nothing was read|Error:/);
      expect(r.detail).toMatchObject({ code: 'struct.data.load-failed' });
    }
    expect((q as StructPluginInternals).host.engine.state.data.cells.size).toBe(1);
    expect(q.models.history.steps.value).toHaveLength(0);
  });
});

describe('a load without what it loads', () => {
  it('names it, and never loads the example its form starts with', async () => {
    const q = await make();
    for (const [id, given, field] of [
      ['data.download', {}, 'url'],
      ['data.load-url', {}, 'url'],
      ['data.load-url', { format: 'mmcif' }, 'url'],
      ['data.load-trajectory', {}, 'model'],
      ['data.load-trajectory', { model: { url: 'fixture:1crn.cif' } }, 'coordinates'],
      ['data.load-entry', {}, 'ids'],
      ['data.load-entry', { source: 'pdb' }, 'ids'],
    ] as const) {
      const r = await (q.commands.run as (id: string, args: object) => Promise<object>)(id, given);
      expect([id, r]).toMatchObject([
        id,
        { ok: false, code: 'invalid', field, message: expect.stringMatching(`"${field}" is required`) },
      ]);
    }
    expect((q as StructPluginInternals).host.engine.state.data.cells.size).toBe(1);
  });

  it('is told to a program that asks, and a form starts with the example', async () => {
    const q = await make();
    const url = q.commands.catalogue().find((c) => c.id === 'data.download')!.arguments[0];
    expect(url).toMatchObject({ name: 'url', required: true });
    expect(url).not.toHaveProperty('value');
    const params = q.commands.get('data.download')!.params!(q.commands.context.value, {} as never) as PD.Params;
    expect(params.url.defaultValue.url).toMatch(/1cbs/);
  });
});

describe('data.load-url', () => {
  it('no URL is said, and one from a form (an `Asset.Url`) is read as its text', async () => {
    const q = await make();
    const none = [
      await q.commands.run('data.load-url', { url: Asset.Url('') }),
      await q.commands.run('data.load-trajectory', { model: { url: Asset.Url('') }, coordinates: {} }),
    ];
    expect(none.map((r) => [r.ok, !r.ok && r.message])).toEqual([
      [false, expect.stringMatching(/a URL to load/)],
      [false, expect.stringMatching(/model: a URL or a file/)],
    ]);
    const r = await q.commands.run('data.load-url', { url: Asset.Url('fixture:1crn.cif') });
    expect(r).toMatchObject({ ok: true });
    expect(structures(q)).toHaveLength(1);
  });

  it('reads through the read policy with its run’s origin: a host a person may read, a URL parameter may not', async () => {
    // the person's policy lists files.test, the URL parameters' lists nothing
    const security = { test: { ...testSecurityDefaults({ hosts: ['files.test'] }), url: testSecurityDefaults().url } };
    const q = await make({ config: { security } });
    const url = 'https://files.test/data/1crn.cif';
    const refused = await q.api.data.loadUrl({ url }, { origin: 'url' });
    expect(refused.ok).toBe(false);
    if (!refused.ok) expect(refused.detail).toMatchObject({ code: 'struct.security.location-refused' });
    // EC-51: nothing half-built, no step
    expect((q as StructPluginInternals).host.engine.state.data.cells.size).toBe(1);
    expect(q.models.history.steps.value).toHaveLength(0);
    const loaded = await ok<LoadResult>(q.api.data.loadUrl({ url }));
    expect(loaded.value.structures).toHaveLength(1);
    // a URL loaded already (EC-50)
    const again = await ok<LoadResult>(q.api.data.loadUrl({ url }));
    expect(again.result.changed).toBe(false);
  });

  it('the format from the extension, else the content: a URL with no extension is sniffed', async () => {
    const q = await make();
    const r = await ok<LoadResult>(q.api.data.loadUrl({ url: 'fixture:1crn.cif?download' }));
    expect(r.value.structures).toHaveLength(1);
  });
});

describe('data.load-data', () => {
  it('text with its format, base64 bytes with `binary`, and `auto` by the content', async () => {
    const q = await make();
    await ok(q.api.data.loadData({ data: text('1crn.cif'), format: 'mmcif' }));
    const b64 = Buffer.from(bytes('1cbs_full.bcif')).toString('base64');
    await ok(q.api.data.loadData({ data: b64, format: 'mmcif', binary: true }));
    await ok(q.api.data.loadData({ data: text('1crn.cif'), format: 'auto' }));
    await q.settle();
    expect(structures(q)).toHaveLength(3);
  });

  it('EC-52: an unknown format fails listing the known formats', async () => {
    const q = await make();
    const r = await q.api.data.loadData({ data: 'hello', format: 'xyz123' });
    expect(r.ok).toBe(false);
    if (!r.ok) {
      expect(r.detail).toMatchObject({ code: 'struct.data.unknown-format' });
      expect(r.message).toContain('mmcif');
    }
  });

  it('data that is not the format says so in words, never an engine error (the reason stays in the detail)', async () => {
    const q = await make();
    for (const [format, label] of [
      ['mmcif', 'mmCIF'],
      ['pdb', 'PDB'],
      ['gro', 'GRO'],
    ] as const) {
      for (const data of ['this is not a structure', ' ']) {
        const r = await q.api.data.loadData({ data, format });
        expect(r.ok).toBe(false);
        if (r.ok) continue;
        expect(r.detail).toMatchObject({ code: 'struct.data.unreadable', data: { format } });
        expect(r.message).toMatch(new RegExp(`^The data could not be read as ${label}(: .*)?\\.`));
        expect(r.message).toContain(data.trim() ? `It begins with '${data}'.` : 'It is empty.');
        expect(r.message).not.toMatch(/undefined|Cannot read|TypeError/);
      }
    }
    expect(structures(q)).toHaveLength(0);
  });

  it("the reason stays the Log entry's detail for Show", async () => {
    const q = await make();
    const r = await q.api.data.loadData({ data: 'this is not a structure', format: 'mmcif' });
    expect(r.ok).toBe(false);
    q.log.model.flush();
    const entry = q.models.log.entries.value.find((e) => e.code === 'struct.data.unreadable');
    expect(entry?.text).toMatch(/^The data could not be read as mmCIF: /);
    expect(typeof entry?.detail).toBe('string');
    expect(entry?.detail).not.toBe('');
  });

  it('a cancel while it parses is a cancel, never the data being unreadable', async () => {
    const controller = new AbortController();
    const { engine } = ((await make()) as StructPluginInternals).host;
    const reader = {
      parse: async () => {
        controller.abort();
        throw new Error('stopped');
      },
    };
    const ctx = { signal: controller.signal, engine } as unknown as LoadContext;
    const format = { id: 'mmcif', label: 'mmCIF' } as RegisteredFormat;
    await expect(parsedBy(ctx, format, reader as never, {} as never)).rejects.toThrow('stopped');
    // not cancelled: the data is unreadable
    const live = { signal: new AbortController().signal, engine } as unknown as LoadContext;
    await expect(parsedBy(live, format, reader as never, {} as never)).rejects.toMatchObject({
      code: 'struct.data.unreadable',
    });
  });
});

/** A stand-in MolViewSpec feature: its format and a `data.load-mvs` that records what it was given. */
function fakeMvs(calls: object[], fail = false): StructFeature {
  const Mvsj: StructFormat = {
    id: 'mvsj',
    label: 'MolViewSpec',
    category: 'mvs',
    extensions: ['mvsj'],
    binary: false,
    command: 'data.load-mvs',
  };
  const Svs: StructFormat = { id: 'svsj', label: 'SeqViewSpec', category: 'svs', extensions: ['svsj'], binary: false };
  const load: StructCommand = {
    id: 'data.load-mvs',
    title: 'Load MolViewSpec',
    category: 'Data',
    effect: 'commit',
    params: () => ({ file: PD.Value<object>({}), snapshots: PD.Optional(PD.Text('replace')) }),
    async run(args) {
      if (fail) throw new Error('not a MolViewSpec');
      calls.push(args);
      return { changed: true };
    },
  };
  return { id: 'fake-mvs', title: 'MolViewSpec', formats: [Mvsj, Svs], commands: () => [load] };
}

describe('data.load-files: the one dispatcher', () => {
  it('EC-55: an unknown file is an issue, the rest still load, one step; what each file became', async () => {
    const q = await make();
    const r = await ok<LoadFilesResult>(
      q.api.data.loadFiles({
        files: [
          { name: '1crn.cif', bytes: bytes('1crn.cif') },
          { name: 'notes.txt', bytes: new TextEncoder().encode('hello') },
        ],
      }),
    );
    expect(r.value.opened).toEqual([
      { name: '1crn.cif', as: 'data' },
      { name: 'notes.txt', as: 'unknown' },
    ]);
    expect(r.value.issues[0]).toMatchObject({ code: 'struct.data.unknown-format', source: 'notes.txt' });
    expect(r.result.message).toContain('1 issue');
    expect(q.models.history.steps.value).toHaveLength(1);
    // only unknown files: the gesture fails as the first did
    const none = await q.api.data.loadFiles({ files: [{ name: 'a.txt', bytes: new Uint8Array([1]) }] });
    expect(none.ok).toBe(false);
  });

  it('EC-56: several sessions: the first opens, the others are said; data files load beside it', async () => {
    const source = await make();
    await ok(source.api.data.loadData({ data: text('1crn.cif'), format: 'mmcif' }));
    const saved = await ok<{ bytes: Uint8Array }>(source.api.session.save({ form: 'archive' }));
    await source.dispose();
    const q = await make();
    const r = await ok<LoadFilesResult>(
      q.api.data.loadFiles({
        files: [
          { name: 'a.molsx', bytes: saved.value.bytes },
          { name: 'b.molsx', bytes: saved.value.bytes },
          { name: '1cbs.cif', bytes: bytes('1cbs_updated.cif') },
        ],
      }),
    );
    await q.settle();
    expect(r.value.opened.map((o) => o.as)).toEqual(['session', 'session', 'data']);
    expect(r.value.issues).toContainEqual(expect.objectContaining({ code: 'struct.data.sessions-dropped' }));
    expect(structures(q)).toHaveLength(2);
    expect(q.models.history.steps.value).toHaveLength(1);
  });

  it('MolViewSpec files merge into one load (the later ones appended), or only the first opens', async () => {
    const calls: { snapshots?: string }[] = [];
    const files = [
      { name: 'a.mvsj', bytes: new TextEncoder().encode('{}') },
      { name: 'b.mvsj', bytes: new TextEncoder().encode('{}') },
      { name: 'c.svsj', bytes: new TextEncoder().encode('{}') },
    ];
    const q = await make({ features: [fakeMvs(calls)] });
    const r = await ok<LoadFilesResult>(q.api.data.loadFiles({ files }));
    expect(calls.map((c) => c.snapshots)).toEqual([undefined, 'append']);
    expect(r.value.opened.map((o) => o.as)).toEqual(['mvs', 'mvs', 'svs']);
    expect(r.value.issues).toContainEqual(expect.objectContaining({ code: 'struct.data.unsupported-file' }));
    await q.dispose();
    calls.length = 0;
    const first = await make({ features: [fakeMvs(calls)], config: { files: { mvsMultiple: 'first' } } });
    const f = await ok<LoadFilesResult>(first.api.data.loadFiles({ files: files.slice(0, 2) }));
    expect(calls).toHaveLength(1);
    expect(f.value.issues).toContainEqual(expect.objectContaining({ code: 'struct.data.mvs-dropped' }));
  });

  it('a composed load that fails fails the gesture, nothing made (EC-51)', async () => {
    const q = await make({ features: [fakeMvs([], true)] });
    const r = await q.api.data.loadFiles({
      files: [
        { name: '1crn.cif', bytes: bytes('1crn.cif') },
        { name: 'a.mvsj', bytes: new TextEncoder().encode('{}') },
      ],
    });
    expect(r.ok).toBe(false);
    if (!r.ok) expect(r.detail).toMatchObject({ code: 'struct.data.load-failed' });
    await q.settle();
    expect(structures(q)).toHaveLength(0);
  });
});

describe('EC-244: a load takes exactly one source', () => {
  it('none or two is `invalid` naming the field', async () => {
    const q = await make();
    const cases = [
      q.api.data.loadFiles({ files: [] }),
      q.api.data.loadEntry({ ids: ' ' }),
      q.api.data.loadUrl({ url: '' }),
      q.api.data.loadData({ data: '', format: 'mmcif' }),
      q.api.data.loadTrajectory({
        model: { url: 'fixture:1crn.cif' },
        coordinates: { url: 'fixture:a.dcd', file: { name: 'a.dcd', bytes: new Uint8Array() } } as never,
      }),
    ];
    const fields = [];
    for (const r of await Promise.all(cases)) {
      expect(r).toMatchObject({ ok: false, code: 'invalid', detail: { code: 'struct.data.source' } });
      fields.push((r as { field?: string }).field);
    }
    expect(fields).toEqual(['files', 'ids', 'url', 'data', 'coordinates']);
  });
});

describe('data.run-action', () => {
  it("an action the tree's root does not offer fails naming the ones it does", async () => {
    const q = await make();
    const r = await q.api.data.runAction({ action: 'Nothing like it' });
    expect(r.ok).toBe(false);
    if (!r.ok) expect(r.detail).toMatchObject({ code: 'struct.data.unknown-action' });
  });
});

describe('`plugin.models.loadActions`', () => {
  it("Home's wells: the built-ins whose command is composed, in order, then the features' own", async () => {
    const own: StructFeature = {
      id: 'anvil',
      title: 'Anvil',
      loadActions: [{ command: 'data.load-url', title: 'Membrane', description: 'From OPM', order: 100 }],
    };
    const q = await make({ features: [own] });
    expect(q.models.loadActions.value.map((a) => a.title)).toEqual([
      'Load structure',
      'Open files',
      'Load file',
      'Load trajectory',
      'Load data',
      'Paste data',
      'Membrane',
    ]);
  });
});

describe('entry ids never change the template’s URL', () => {
  it('an id with `..`, `?`, `#`, `@` or `/` is refused naming `ids`; an unknown provider names `provider`', async () => {
    const path = { label: 'P', url: 'https://files.test/{id}/x.cif', format: 'mmcif', binary: false };
    const q = await make({ config: { data: { entries: { path } } } });
    for (const id of ['../../../x', '1crn?x=', '1crn#', '1crn@evil.test', '1c/rn']) {
      const r = await q.api.data.loadEntry({ ids: [id], source: 'path' });
      expect(r).toMatchObject({ ok: false, code: 'invalid', field: 'ids', detail: { code: 'struct.data.bad-id' } });
    }
    const p2 = await q.api.data.loadEntry({ ids: '1cbs', provider: 'nowhere' });
    expect(p2).toMatchObject({ ok: false, field: 'provider', detail: { code: 'struct.data.unknown-provider' } });
    expect(q.models.history.steps.value).toHaveLength(0);
  });
});

describe('`data.run-action` reads around the policy: a person’s or a host’s only', () => {
  it('a `url`, `file` or `link` run is refused; a person’s reaches the actions', async () => {
    const q = await make();
    for (const origin of ['url', 'file'] as const) {
      const r = await q.api.data.runAction({ action: 'Download Structure' }, { origin });
      expect(r).toMatchObject({ ok: false, detail: { code: 'struct.data.origin-refused' } });
    }
    expect((await q.api.data.runAction({ action: 'Download Structure' }, { origin: 'link' })).ok).toBe(false);
    const person = await q.api.data.runAction({ action: 'Download Structure' });
    expect(person).toMatchObject({ ok: false, detail: { code: 'struct.data.unknown-action' } });
  });
});

describe('a format another command opens gets what it reads', () => {
  it('a session as base64 through `load-data` opens decoded; a copy load of a session passes no `copy`', async () => {
    const source = await make();
    await ok(source.api.data.loadData({ data: text('1crn.cif'), format: 'mmcif' }));
    const saved = await ok<{ bytes: Uint8Array }>(source.api.session.save({ form: 'archive' }));
    await source.dispose();
    const q = await make();
    const data = Buffer.from(saved.value.bytes).toString('base64');
    await ok(q.api.data.loadData({ data, format: 'molsx', binary: true }));
    await ok(q.api.data.loadData({ data, format: 'molsx', binary: true, copy: true }));
    await q.settle();
    expect(structures(q)).toHaveLength(1);
  });
});

describe('sizes are bounded before anything is read', () => {
  it('an oversize file and oversize base64 are refused before they are read or decoded', async () => {
    const q = await make({ config: { security: { bounds: { dataFileBytes: 1000 } } } });
    const file = new File([new Uint8Array(2000)], 'big.cif');
    const read = vi.spyOn(file, 'arrayBuffer');
    const slice = vi.spyOn(file, 'slice');
    const r = await q.api.data.loadFiles({ files: [file] });
    expect(r).toMatchObject({ ok: false, detail: { code: 'struct.security.bound-exceeded' } });
    expect(read).not.toHaveBeenCalled();
    expect(slice).not.toHaveBeenCalled();
    const atob = vi.spyOn(globalThis, 'atob');
    const b64 = await q.api.data.loadData({ data: 'A'.repeat(2000), format: 'mmcif', binary: true });
    expect(b64).toMatchObject({ ok: false, detail: { code: 'struct.security.bound-exceeded' } });
    expect(atob).not.toHaveBeenCalled();
    await q.dispose();
    // a file within the bound is sniffed from its first bytes only, then read whole when it loads
    const small = new File([text('1crn.cif')], 'crambin');
    const head = vi.spyOn(small, 'slice');
    const within = await make();
    await ok(within.api.data.loadFiles({ files: [small] }));
    expect(head).toHaveBeenCalledWith(0, 1 << 16);
  });
});

describe('the loads’ chunk', () => {
  it('a failed fetch is `struct.data.chunk-failed` and is fetched again next time', async () => {
    let calls = 0;
    const chunk = lazyChunk(async () => {
      if (++calls === 1) throw new Error('offline');
      return 'loaded';
    });
    await expect(chunk()).rejects.toMatchObject({ code: 'struct.data.chunk-failed' });
    await expect(chunk()).resolves.toBe('loaded');
    await expect(chunk()).resolves.toBe('loaded');
    expect(calls).toBe(2);
  });
});
