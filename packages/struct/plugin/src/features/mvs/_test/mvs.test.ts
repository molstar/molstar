/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { afterEach, describe, expect, it } from 'vitest';
import { Zip } from '@molstar/core/util/zip/zip';
import type { StructPluginConfigPatch } from '../../../config.js';
import type { LoadEvent, LoadFilesResult, LoadResult } from '../../../load/types.js';
import type { StructPluginInternals } from '../../../plugin.js';
import { SecurityConfigDefaults } from '../../../security/config.js';
import { judgeRead, testSecurityDefaults } from '../../../security/policy.js';
import { testStructPlugin } from '../../../testing.js';
import { Snapshots } from '../../snapshots/index.js';
import { Mvs } from '../index.js';

const example = (name: string) => readFileSync(new URL(`../../../../../../../data/examples/${name}`, import.meta.url));

/** A MolViewSpec tree reading one structure: polymer as cartoon. */
const tree = (url: string, format: 'bcif' | 'mmcif') => ({
  kind: 'root',
  children: [
    {
      kind: 'download',
      params: { url },
      children: [
        {
          kind: 'parse',
          params: { format },
          children: [
            {
              kind: 'structure',
              params: { type: 'model' },
              children: [
                {
                  kind: 'component',
                  params: { selector: 'polymer' },
                  children: [{ kind: 'representation', params: { type: 'cartoon' } }],
                },
              ],
            },
          ],
        },
      ],
    },
  ],
});
const Metadata = { version: '1', timestamp: '2026-01-01T00:00:00Z' };
const single = (url: string, format: 'bcif' | 'mmcif' = 'bcif') =>
  JSON.stringify({ metadata: Metadata, root: tree(url, format) });
const story = (url: string, keys = ['a', 'b']) =>
  JSON.stringify({
    kind: 'multiple',
    metadata: Metadata,
    snapshots: keys.map((key) => ({ root: tree(url, 'bcif'), metadata: { key, title: key.toUpperCase() } })),
  });

/** The fixture host the person may read; a file's reads may not, unless `file` too. */
const hosts = (fileToo: boolean): StructPluginConfigPatch => {
  const all = testSecurityDefaults({ hosts: ['files.test'] });
  return { security: { test: fileToo ? all : { ...all, file: testSecurityDefaults().file } } };
};

let p: StructPluginInternals | undefined;
afterEach(async () => {
  await p?.dispose();
  p = undefined;
});

async function make(config?: StructPluginConfigPatch) {
  p = (await testStructPlugin({
    features: [Snapshots, Mvs],
    fixtures: ['1cbs_full.bcif', '1crn.cif'],
    ...(config ? { config } : {}),
  })) as StructPluginInternals;
  return p;
}

const value = async <T>(r: Promise<{ ok: boolean; value?: unknown; message?: string; detail?: unknown }>) => {
  const out = await r;
  if (!out.ok) throw Object.assign(new Error(out.message), { detail: out.detail });
  return out.value as T;
};

describe('data.load-mvs', () => {
  it('loads onto the story: its snapshots replace the list, or are appended; the chosen one shows', async () => {
    const q = await make();
    const r = await value<LoadResult>(
      q.api.data.loadMvs({ data: story('fixture:1cbs_full.bcif'), firstSnapshot: 'b' }),
    );
    await q.settle();
    expect(r.structures.length).toBeGreaterThan(0);
    expect(q.models.snapshots.steps.value.map((s) => s.key)).toEqual(['a', 'b']);
    expect(q.models.history.steps.value).toHaveLength(1);
    // a step is the engine's by its content: another document's steps are appended beside
    const crn = JSON.stringify({
      kind: 'multiple',
      metadata: Metadata,
      snapshots: ['c', 'd'].map((key) => ({ root: tree('fixture:1crn.cif', 'mmcif'), metadata: { key } })),
    });
    await value(q.api.data.loadMvs({ data: crn, snapshots: 'append' }));
    expect(q.models.snapshots.steps.value).toHaveLength(4);
    await value(q.api.data.loadMvs({ data: single('fixture:1cbs_full.bcif') }));
    expect(q.models.snapshots.steps.value).toHaveLength(1);
  });

  it('sets the camera itself unless kept: `loaded` says so and frame-on-load leaves it', async () => {
    const q = await make();
    const heard: LoadEvent[] = [];
    q.registry.listen('loaded', (e) => heard.push(e as LoadEvent));
    await value(q.api.data.loadMvs({ data: single('fixture:1cbs_full.bcif') }));
    await value(q.api.data.loadMvs({ data: single('fixture:1crn.cif', 'mmcif'), camera: 'keep', extensions: false }));
    expect(heard.map((e) => e.camera)).toEqual([true, false]);
    expect(q.behaviors.list().find((b) => b.id === 'camera.behavior.frame-on-load')?.last).toBeUndefined();
  });

  it('EC-58: a document that fails validation changes nothing', async () => {
    const q = await make();
    await value(q.api.data.loadMvs({ data: single('fixture:1cbs_full.bcif') }));
    const cells = q.host.engine.state.data.cells.size;
    const bad = JSON.stringify({ metadata: Metadata, root: { kind: 'root', children: [{ kind: 'nonsense' }] } });
    const r = await q.api.data.loadMvs({ data: bad });
    expect(r.ok).toBe(false);
    const notJson = await q.api.data.loadMvs({ data: '{ not json' });
    expect(notJson).toMatchObject({ ok: false, detail: { code: 'struct.mvs.invalid' } });
    await q.settle();
    expect(q.host.engine.state.data.cells.size).toBe(cells);
    expect(q.models.history.steps.value).toHaveLength(1);
  });

  it("draws what the document names with the runtime's params: a surface, a thin ball-and-stick", async () => {
    const q = await make();
    const root = tree('fixture:1cbs_full.bcif', 'bcif');
    const structure = root.children[0].children[0].children[0];
    structure.children.push({
      kind: 'component',
      params: { selector: 'ligand' },
      children: [{ kind: 'representation', params: { type: 'ball_and_stick' } }],
    });
    structure.children.push({
      kind: 'component',
      params: { selector: 'polymer' },
      children: [{ kind: 'representation', params: { type: 'surface' } }],
    });
    await value(q.api.data.loadMvs({ data: JSON.stringify({ metadata: Metadata, root }) }));
    await q.settle();
    type Repr = { type: { name: string; params: { sizeFactor?: number } }; sizeTheme: { name: string } };
    const reprs = [...q.host.engine.state.data.cells.values()]
      .map((c) => c.transform.params as Repr | undefined)
      .filter((r): r is Repr => !!r?.type && !!r.sizeTheme);
    // the runtime's own sizes: a thin ball-and-stick, a surface by atom radius (`physical`)
    expect(reprs.find((r) => r.type.name === 'ball-and-stick')?.type.params.sizeFactor).toBe(0.5);
    expect(reprs.find((r) => r.type.name === 'molecular-surface')?.sizeTheme.name).toBe('physical');
    for (const c of q.host.engine.state.data.cells.values()) expect(c.status).not.toBe('error');
  });

  it('a theme it names that the plugin cannot register: drawn with the default, said on the load', async () => {
    const q = await make();
    const root = tree('fixture:1cbs_full.bcif', 'bcif');
    const repr = root.children[0].children[0].children[0].children[0].children[0] as { children?: object[] };
    repr.children = [
      { kind: 'color', custom: { molstar_color_theme_name: 'no-such-theme' }, params: { color: 'red' } },
    ];
    const r = await value<LoadResult>(q.api.data.loadMvs({ data: JSON.stringify({ metadata: Metadata, root }) }));
    expect(r.issues.map((i) => i.code)).toContain('struct.mvs.names-missing');
    expect(r.issues[0].message).toContain('no-such-theme');
  });

  it('EC-244: exactly one source', async () => {
    const q = await make();
    const r = await q.commands.run('data.load-mvs', { url: 'fixture:a.mvsj', data: '{}' } as never);
    expect(r).toMatchObject({ ok: false, code: 'invalid', detail: { code: 'struct.data.source' } });
  });

  it('a .mvsj dropped is one load and one `loaded`', async () => {
    const q = await make();
    const heard: LoadEvent[] = [];
    q.registry.listen('loaded', (e) => heard.push(e as LoadEvent));
    const bytes = new TextEncoder().encode(single('fixture:1cbs_full.bcif'));
    const r = await value<LoadFilesResult>(q.api.data.loadFiles({ files: [{ name: 'view.mvsj', bytes }] }));
    expect(r.opened).toEqual([{ name: 'view.mvsj', as: 'mvs' }]);
    expect(heard).toHaveLength(1);
  });
});

describe('a MolViewSpec story stepped', () => {
  /**
   * Step 1 shows the ligand as its own component (as Kinase's first step its label: a label's text needs a canvas,
   * headless), step 2 does not: a step's state replaces the one before.
   */
  const stepped = () => {
    const withLigand = tree('fixture:1cbs_full.bcif', 'bcif');
    const structure = withLigand.children[0].children[0].children[0] as { children: object[] };
    structure.children.push({
      kind: 'component',
      params: { selector: 'ligand' },
      children: [{ kind: 'representation', params: { type: 'ball_and_stick' } }],
    });
    return JSON.stringify({
      kind: 'multiple',
      metadata: Metadata,
      snapshots: [
        { root: withLigand, metadata: { key: 'one', title: 'One', description: 'first' } },
        { root: tree('fixture:1cbs_full.bcif', 'bcif'), metadata: { key: 'two', title: 'Two', description: 'second' } },
      ],
    });
  };
  const ligands = (q: StructPluginInternals) =>
    [...q.host.engine.state.data.cells.values()].filter(
      (c) => c.obj && JSON.stringify(c.transform.params ?? {}).includes('ball-and-stick'),
    ).length;

  it("snapshot.next shows the next step's scene: step 1's ligand is gone on step 2, back on step 1", async () => {
    const q = await make();
    await value(q.api.data.loadMvs({ data: stepped() }));
    await q.settle();
    expect(q.models.snapshots.current.value).toBe('one');
    expect(ligands(q)).toBeGreaterThan(0);
    await value(q.commands.run('snapshot.next', {}));
    await q.settle();
    expect(q.models.snapshots.current.value).toBe('two');
    expect(ligands(q)).toBe(0);
    await value(q.commands.run('snapshot.previous', {}));
    await q.settle();
    expect(q.models.snapshots.current.value).toBe('one');
    expect(ligands(q)).toBeGreaterThan(0);
  });
});

describe('MolViewSpec reads go through the read policy as the file’s', () => {
  it('a document’s URL reads as `file`: a host only the person may read is refused, nothing made', async () => {
    const q = await make(hosts(false));
    const r = await q.api.data.loadMvs({ data: single('https://files.test/1cbs_full.bcif') });
    expect(r.ok).toBe(false);
    await q.settle();
    expect(q.models.scene.resolveStructures().refs).toHaveLength(0);
    await q.dispose();
    const allowed = await make(hosts(true));
    await value(allowed.api.data.loadMvs({ data: single('https://files.test/1cbs_full.bcif') }));
  });

  it("in Node the plugin runs on Node's defaults: a document's link to an unlisted host is refused", async () => {
    // no `document`: the config's default host is `node` (a server fetching what a file names is request forgery)
    const host = SecurityConfigDefaults().security.host;
    expect(host).toBe('node');
    const q = await make({ security: { host } });
    const r = await q.api.data.loadMvs({ data: single('https://files.test/1cbs_full.bcif') });
    expect(r.ok).toBe(false);
    expect(q.issues.value.some((i) => i.code === 'struct.security.location-refused')).toBe(true);
    expect(q.models.scene.resolveStructures().refs).toHaveLength(0);
  });

  it("a MolViewSpec held in a session: the session's open reads its URLs as the file's", async () => {
    const source = await make(hosts(true));
    await value(source.api.data.loadMvs({ data: single('https://files.test/1cbs_full.bcif') }));
    const saved = await value<{ bytes: Uint8Array }>(source.api.session.save({ form: 'archive' }));
    await source.dispose();
    // the person may read files.test, a file may not: the open's reads are the file's
    const q = await make(hosts(false));
    const opened = await q.api.session.open({ file: { name: 'mvs.molsx', bytes: saved.bytes } });
    expect(opened.ok).toBe(false);
    expect(q.issues.value.some((i) => i.code === 'struct.security.location-refused')).toBe(true);
    await q.dispose();
    const allowed = await make(hosts(true));
    await value(allowed.api.session.open({ file: { name: 'mvs.molsx', bytes: saved.bytes } }));
    expect(allowed.models.scene.resolveStructures().refs.length).toBeGreaterThan(0);
  });

  it('an .mvsx reads its own entries as `arcp:`; any other `arcp:` is refused', async () => {
    const q = await make();
    const index = new TextEncoder().encode(single('1crn.cif', 'mmcif'));
    const archive = await q.host.engine.runTask(
      Zip({ 'index.mvsj': index as Uint8Array<ArrayBuffer>, '1crn.cif': new Uint8Array(example('1crn.cif')) }),
    );
    const r = await value<LoadResult>(q.api.data.loadMvs({ data: new Uint8Array(archive) }));
    expect(r.structures.length).toBeGreaterThan(0);
    // the policy: only an archive the plugin opened
    const defaults = testSecurityDefaults();
    expect(
      judgeRead('arcp://ni,other/1crn.cif', 'file', defaults, {}, { archives: new Set(['ni,mine']) }),
    ).toMatchObject({ allowed: false, code: 'struct.security.location-refused' });
    expect(judgeRead('arcp://ni,mine/1crn.cif', 'file', defaults, {}, { archives: new Set(['ni,mine']) }).allowed).toBe(
      true,
    );
    const other = await q.api.data.loadMvs({ data: single('arcp://ni,another/1crn.cif', 'mmcif') });
    expect(other.ok).toBe(false);
    expect(q.issues.value.some((i) => i.code === 'struct.security.location-refused')).toBe(true);
  });
});
