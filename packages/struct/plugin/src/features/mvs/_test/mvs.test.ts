/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { Zip } from '@molstar/core/util/zip/zip';
import type { StructPluginConfigPatch } from '../../../config.js';
import type { StructMediaPort } from '../../../engine/ports.js';
import type { LoadEvent, LoadFilesResult, LoadMvsResult, LoadResult } from '../../../load/types.js';
import type { StructPluginInternals } from '../../../plugin.js';
import { SecurityConfigDefaults } from '../../../security/config.js';
import { judgeRead, testSecurityDefaults } from '../../../security/policy.js';
import { testStructPlugin } from '../../../testing.js';
import { Audio } from '../../audio/index.js';
import { Snapshots } from '../../snapshots/index.js';
import { addressOf, heldLocation } from '../../../load/described.js';
import { securityPartOf } from '../../security/index.js';
import { SessionReader } from '../../../session/read.js';
import { Asset } from '@molstar/core/util/assets';
import { archiveEntry, archiveOf } from '@molstar/mvs/archive-entry';
import { loadMVS } from '@molstar/mvs/load';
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

async function make(config?: StructPluginConfigPatch, media?: StructMediaPort) {
  p = (await testStructPlugin({
    features: [Snapshots, Mvs, Audio],
    fixtures: ['1cbs_full.bcif', '1crn.cif', 'volume-blob.ccp4', 'audio/AudioMOM1_C.mp3'],
    ...(media ? { media } : {}),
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
    // JSON that is no story and no scene
    for (const data of ['{}', 'null', '[]', '{"kind":"multiple"}', '{"kind":"multiple","snapshots":[null]}'])
      expect(await q.api.data.loadMvs({ data }), data).toMatchObject({
        ok: false,
        message: expect.stringContaining('no scene in it. A scene has a `root`'),
        detail: { code: 'struct.mvs.invalid' },
      });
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

  it('a surface colored by a volume, or another structure, of the document', async () => {
    const q = await make();
    const colored = (name: string, of: object) => ({
      kind: 'component',
      params: { selector: 'ligand' },
      children: [
        {
          kind: 'representation',
          params: { type: 'ball_and_stick' },
          children: [
            { kind: 'color', custom: { molstar_color_theme_name: name, molstar_color_theme_params: of }, params: {} },
          ],
        },
      ],
    });
    const root = tree('fixture:1cbs_full.bcif', 'bcif');
    const structure = root.children[0].children[0].children[0] as { children: object[]; ref?: string };
    structure.ref = 'whole';
    structure.children.push(
      colored('external-volume', { volume: { ref: 'map' } }),
      colored('external-structure', { structure: { ref: 'whole' } }),
    );
    (root.children as object[]).unshift({
      kind: 'download',
      params: { url: 'fixture:volume-blob.ccp4' },
      children: [{ kind: 'parse', params: { format: 'map' }, children: [{ kind: 'volume', params: {}, ref: 'map' }] }],
    });
    const r = await value<LoadResult>(q.api.data.loadMvs({ data: JSON.stringify({ metadata: Metadata, root }) }));
    expect(r.issues).toEqual([]);
    await q.settle();
    type Theme = { name: string; params: { volume?: { getValue(): unknown }; structure?: { getValue(): unknown } } };
    const themes = [...q.host.engine.state.data.cells.values()]
      .map((c) => (c.transform.params as { colorTheme?: Theme } | undefined)?.colorTheme)
      .filter((t): t is Theme => !!t?.name.startsWith('external-'));
    expect(themes.map((t) => t.name).sort()).toEqual(['external-structure', 'external-volume']);
    for (const { params } of themes) expect((params.volume ?? params.structure)!.getValue()).toBeTruthy();
  });

  it('an animated surface colored by a volume of the document: every frame is drawn', async () => {
    const q = await make();
    const root = tree('fixture:1cbs_full.bcif', 'bcif');
    const representation = {
      kind: 'representation',
      params: { type: 'backbone' },
      children: [
        {
          kind: 'color',
          custom: {
            molstar_color_theme_name: 'external-volume',
            molstar_color_theme_params: { volume: { ref: 'map' } },
          },
        },
        { kind: 'opacity', ref: 'fade', params: { opacity: 0 } },
      ],
    };
    const structure = root.children[0].children[0].children[0] as { children: object[] };
    structure.children.push({ kind: 'component', params: { selector: 'polymer' }, children: [representation] });
    (root.children as object[]).unshift({
      kind: 'download',
      params: { url: 'fixture:volume-blob.ccp4' },
      children: [{ kind: 'parse', params: { format: 'map' }, children: [{ kind: 'volume', params: {}, ref: 'map' }] }],
    });
    const interpolate = { kind: 'scalar', target_ref: 'fade', property: 'opacity', duration_ms: 200, start: 0, end: 1 };
    const animation = { kind: 'animation', children: [{ kind: 'interpolate', params: interpolate }] };
    const snapshots = [{ root, animation, metadata: { key: 'a', title: 'A' } }];
    await value(q.api.data.loadMvs({ data: JSON.stringify({ kind: 'multiple', metadata: Metadata, snapshots }) }));
    await q.settle();
    const { data } = q.host.engine.state;
    const { frames } = q.host.engine.managers.snapshot.current!.snapshot.transition!;
    for (const frame of [frames[1], frames.at(-1)!]) {
      await q.host.engine.runTask(data.setSnapshot(frame.data!));
      const cells = [...data.cells.values()];
      expect(cells.filter((c) => c.status === 'error').map((c) => c.errorText)).toEqual([]);
      const theme = cells.map((c) => c.transform.params?.colorTheme).find((t) => t?.name === 'external-volume');
      expect(theme.params.volume.getValue()).toBeTruthy();
    }
  });

  it('a ref its theme names that no node has: drawn with the default, said on the load', async () => {
    const q = await make();
    const root = tree('fixture:1cbs_full.bcif', 'bcif');
    const repr = root.children[0].children[0].children[0].children[0].children[0] as { children?: object[] };
    const custom = {
      molstar_color_theme_name: 'external-volume',
      molstar_color_theme_params: { volume: { ref: 'mapp' } },
    };
    repr.children = [{ kind: 'color', custom }];
    const text = JSON.stringify({ metadata: Metadata, root });
    for (const document of [undefined, 'doc']) {
      const r = await value<LoadResult>(q.api.data.loadMvs({ data: text, ...(document ? { document } : {}) }));
      expect(r.issues.map((i) => i.code)).toContain('struct.mvs.ref-unresolved');
      expect(r.issues).toHaveLength(1);
      expect(r.issues[0].message).toContain("no 'mapp'");
      expect([...q.host.engine.state.data.cells.values()].filter((c) => c.status === 'error')).toEqual([]);
    }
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

  describe('what the texts and commands of a story in an .mvsx name', () => {
    const at = (n: number) => new Uint8Array([n, n, n]);
    /** A story whose structure is not in it; `sound` is `a.mp3`'s bytes. */
    const mvsx = async (
      q: StructPluginInternals,
      sound: number,
      files: Record<string, Uint8Array> = {},
      url?: string,
    ) =>
      new Uint8Array(
        await q.host.engine.runTask(
          Zip({
            'index.mvsj': new TextEncoder().encode(url ? single(url, 'mmcif') : story('fixture:1crn.cif')) as never,
            'a.mp3': at(sound) as never,
            ...(files as object),
          }),
        ),
      );
    const player = () => {
      const opened: number[] = [];
      const media: StructMediaPort = {
        open: (s) => {
          opened.push(s.bytes[0]);
          return { play: async () => {}, pause: () => {}, onState: () => () => {}, dispose: () => {} } as never;
        },
      };
      return { opened, media };
    };
    const play = async (q: StructPluginInternals, src: string) => {
      const r = await q.commands.run('audio.play', { src }, { origin: 'link' });
      return r.ok ? true : r.detail?.code;
    };
    const cif = () => ({ '1crn.cif': new Uint8Array(example('1crn.cif')) });

    it('is its entry by its whole path, wherever its structures are from', async () => {
      const { opened, media } = player();
      const q = await make(undefined, media);
      const files = { 'sound/b c.mp3': at(2), 'sound/a.mp3': at(3), 'é.mp3': at(4) };
      await value(q.api.data.loadMvs({ data: await mvsx(q, 1, { ...files, ...cif() }, '1crn.cif') }));
      const names = [
        'a.mp3',
        './a.mp3',
        '../../a.mp3',
        '/sound/../a.mp3',
        'sound/a.mp3',
        'sound/b%20c.mp3',
        '%c3%a9.mp3',
      ];
      for (const src of names) {
        expect(await play(q, src), src).toBe(true);
        await q.commands.run('audio.close', {}, { origin: 'link' });
      }
      expect(opened).toEqual([1, 1, 1, 1, 3, 2, 4]);
      const held = q.host.engine.managers.markdownExtensions;
      expect(await held.tryResolveUri('./a.mp3')).toBe('data:audio/mpeg;base64,AQEB');
      expect(await held.tryResolveUri('c.mp3')).toBeUndefined();
    });

    it('one it lacks says so, and is not looked for beside the page', async () => {
      const { opened, media } = player();
      const q = await make(undefined, media);
      await value(q.api.data.loadMvs({ data: await mvsx(q, 1) }));
      for (const src of ['b.mp3', 'sound/a.mp3', '//other/a.mp3', '..%2fa.mp3', 'arcp://other/a.mp3'])
        expect(await play(q, src), src).toBe('struct.mvs.not-in-archive');
      expect(opened).toEqual([]);
      const { snapshots } = q.models;
      expect(snapshots.hasPicture('b.png')).toBe(true);
      await expect(snapshots.picture('b.png', { held: true })).rejects.toThrow('not in the story’s file');
      // an address of its own is no name in it
      expect(snapshots.hasPicture('https://files.test/b.png')).toBe(false);
    });

    it('of two stories, is the one’s shown; a step edited names its files too', async () => {
      const { opened, media } = player();
      const q = await make(undefined, media);
      await value(q.api.data.loadMvs({ data: await mvsx(q, 1) }));
      const other = await mvsx(q, 2, { 'b.mp3': at(5) }, 'fixture:1crn.cif');
      await value(q.api.data.loadMvs({ data: other, snapshots: 'append' }));
      const { snapshots } = q.models;
      const keys = snapshots.steps.value.map((s) => s.key);
      expect(keys).toHaveLength(3);
      for (const [key, sound] of [
        [keys[0], 1],
        [keys[2], 2],
        [keys[1], 1],
      ] as const) {
        await value(q.commands.run('snapshot.apply', { key }, { origin: 'person' }));
        expect(await play(q, 'a.mp3')).toBe(true);
        expect(opened.at(-1), key).toBe(sound);
      }
      await value(q.commands.run('snapshot.apply', { key: keys[2] }, { origin: 'person' }));
      await value(
        q.commands.run(
          'snapshot.set-description',
          { key: keys[2], description: '[b](!play-audio=b.mp3)' },
          { origin: 'person' },
        ),
      );
      await value(q.commands.run('snapshot.retake', { key: keys[2] }, { origin: 'person' }));
      expect(await play(q, 'b.mp3')).toBe(true);
      expect(snapshots.steps.value[2].description).toBe('[b](!play-audio=b.mp3)');
    });

    it('is there as long as its story is: a step added, Undo, a session saved and opened elsewhere', async () => {
      const { opened, media } = player();
      const q = await make(undefined, media);
      const files = () => q.host.engine.managers.asset.assets.filter((a) => a.tag === 'mvsx-file').length;
      await value(q.api.data.loadMvs({ data: await mvsx(q, 1, cif(), '1crn.cif') }));
      await value(q.commands.run('snapshot.add', { title: 'mine' }, { origin: 'person' }));
      expect(await play(q, 'a.mp3')).toBe(true);
      const saved = await value<{ bytes: Uint8Array }>(q.api.session.save({ form: 'archive' }));
      await value(q.api.data.loadMvs({ data: single('fixture:1crn.cif', 'mmcif') }));
      expect(files()).toBe(2);
      await value(q.commands.run('history.undo', {}, { origin: 'person' }));
      expect(await play(q, './a.mp3')).toBe(true);
      await q.dispose();

      const again = await make(undefined, media);
      const file = { name: 'a.molsx', bytes: saved.bytes };
      await value(again.api.session.open({ file }));
      expect(again.models.scene.resolveStructures().refs.length).toBe(1);
      expect(await play(again, 'a.mp3')).toBe(true);
      expect(await play(again, 'b.mp3')).toBe('struct.mvs.not-in-archive');
      expect(opened).toEqual([1, 1, 1]);
      // and saved again from there
      const twice = await value<{ bytes: Uint8Array }>(again.api.session.save({ form: 'archive' }));
      await value(again.api.session.open({ file: { ...file, bytes: twice.bytes } }));
      await value(again.commands.run('audio.close', {}, { origin: 'link' }));
      expect(await play(again, 'a.mp3')).toBe(true);
    });

    it('by its bare name in the archive where no path says it, as 5.x did', async () => {
      const q = await make();
      const files = { 'img/logo.png': at(7), 'img/b c.png': at(8) };
      await value(q.api.data.loadMvs({ data: await mvsx(q, 1, files) }));
      const md = q.host.engine.managers.markdownExtensions;
      expect(await md.tryResolveUri('logo.png')).toBe('data:image/png;base64,BwcH');
      expect(await md.tryResolveUri('b%20c.png')).toBe('data:image/png;base64,CAgI');
      expect(md.tryResolveUri('other/logo.png')).toBeUndefined();
    });

    it('a story that does not say where it is from has none of them, nor a file of the person’s', async () => {
      const { opened, media } = player();
      const q = await make(undefined, media);
      await value(q.api.data.loadMvs({ data: await mvsx(q, 1) }));
      const { asset, markdownExtensions } = q.host.engine.managers;
      const mine = Asset.File(new File([at(9)], 'mine.mp3'));
      asset.set(mine, mine.file!);
      await value(q.api.data.loadMvs({ data: single('fixture:1crn.cif', 'mmcif') }));
      expect(asset.assets.some((a) => a.file.name === 'a.mp3')).toBe(true);
      for (const src of ['a.mp3', 'mine.mp3']) {
        expect(markdownExtensions.tryResolveUri(src), src).toBeUndefined();
        expect(await play(q, src), src).not.toBe(true);
      }
      expect(opened).toEqual([]);
    });

    it('an address written otherwise, a name of a Mac’s zip', async () => {
      const q = await make();
      await value(q.api.data.loadMvs({ data: await mvsx(q, 1, { ['é.mp3'.normalize('NFD')]: at(4) }) }));
      const { asset, snapshot } = q.host.engine.managers;
      const { sourceUrl } = snapshot.current!;
      const id = archiveOf(sourceUrl)!;
      for (const s of [sourceUrl!, ` ${sourceUrl}`, sourceUrl!.replace('arcp:', 'ARCP:')]) {
        expect(archiveOf(s), s).toBe(id);
        expect(archiveEntry(asset, s, 'é.mp3'.normalize('NFC')), s).toBeInstanceOf(File);
      }
      // a session that names it in such a way and does not hold it has nothing of it
      const reader = new SessionReader(undefined, new Map());
      for (const s of [` ${sourceUrl}`, sourceUrl!.replace('arcp:', 'ARCP:')])
        expect(archiveEntry(asset, reader.source(s), 'a.mp3')).toBe('missing');
    });

    it('goes with the last step of Undo that has it, and may no longer be read', async () => {
      const q = await make({ history: { limit: 2 } });
      const { allowed } = { allowed: securityPartOf(q.config)!.archives };
      const files = () => q.host.engine.managers.asset.assets.filter((a) => a.tag === 'mvsx-file').length;
      const next = () => value(q.api.data.loadMvs({ data: single('fixture:1crn.cif', 'mmcif') }));
      await value(q.api.data.loadMvs({ data: await mvsx(q, 1) }));
      const seen: number[][] = [];
      for (let i = 0; i < 4; i++) {
        await next();
        seen.push([files(), allowed.size]);
      }
      expect(seen).toEqual([
        [1, 1],
        [1, 1],
        [0, 0],
        [0, 0],
      ]);
    });

    it('counts with what Undo holds', async () => {
      const q = await make({ history: { maxCheckpointBytes: 1000 } });
      await value(q.api.data.loadMvs({ data: await mvsx(q, 1, { 'big.mp3': new Uint8Array(5000) }) }));
      const files = () => q.host.engine.managers.asset.assets.filter((a) => a.tag === 'mvsx-file').length;
      expect(files()).toBe(2);
      await value(q.api.data.loadMvs({ data: single('fixture:1crn.cif', 'mmcif') }));
      expect(files()).toBe(0);
      expect(q.issues.value.map((i) => i.code)).toContain('struct.history.archive-dropped');
    });

    it('of a story longer than any text, its frames sharing most of it: opens, and a save says why not', async () => {
      const { media } = player();
      const q = await make(undefined, media);
      const { snapshot, asset } = q.host.engine.managers;
      await value(q.api.data.loadMvs({ data: await mvsx(q, 1) }));
      const e = snapshot.state.entries.get(0)!;
      let shared: unknown = [e.sourceUrl];
      for (let i = 0; i < 40; i++) shared = [shared, shared];
      const { sourceUrl: _, ...rest } = e;
      const cell = { ref: 'x', parent: '-=root=-', transformer: 'ms-plugin.download', params: { shared } };
      const frame = { durationInMs: 1, data: { tree: { transforms: [cell] } } };
      snapshot.clear();
      snapshot.add({ ...rest, snapshot: { ...e.snapshot, transition: { frames: [frame] } } } as never);
      await value(q.api.data.loadMvs({ data: single('fixture:1crn.cif', 'mmcif'), snapshots: 'append' }));
      expect(asset.assets.filter((a) => a.tag === 'mvsx-file')).toHaveLength(1);
      const saved = await q.api.session.save({ form: 'archive' });
      expect(saved.ok ? 'saved' : saved.detail?.code).toBe('struct.session.too-large');
    });

    it('its own bytes, whatever a session held under its address', async () => {
      const { opened, media } = player();
      const q = await make(undefined, media);
      const archive = await mvsx(q, 1);
      await value(q.api.data.loadMvs({ data: archive }));
      const { asset } = q.host.engine.managers;
      const own = asset.assets.find((a) => a.file.name === 'a.mp3')!;
      asset.set(own.asset, new File([at(9)], 'a.mp3'), { isStatic: true, tag: 'mvsx-file' });
      await value(q.api.data.loadMvs({ data: archive }));
      expect(await play(q, 'a.mp3')).toBe(true);
      expect(opened).toEqual([1]);
    });
  });

  it('a password in the story’s address is on none of its steps, so in no saved state', async () => {
    const q = await make(hosts(true));
    const { engine } = q.host;
    await value(q.api.data.loadMvs({ data: single('fixture:1crn.cif', 'mmcif') }));
    const at = 'https://user:PASS@files.test/s.mvsj?u=https%3A%2F%2Fme%3APASS%40b.test%2F&k=1';
    await loadMVS(engine, JSON.parse(story('fixture:1cbs_full.bcif')), { sourceUrl: at });
    expect(engine.managers.snapshot.current!.sourceUrl).toBe('https://files.test/s.mvsj?u=https%3A%2F%2Fb.test%2F&k=1');
    const text = await ((await engine.managers.snapshot.serialize({ type: 'molj' })) as Blob).text();
    expect(text).toContain('files.test/s.mvsj');
    expect(text).not.toContain('PASS');
  });

  it('a relative address in a story that is no archive is against the story’s own', async () => {
    const q = await make();
    const { snapshot } = q.host.engine.managers;
    snapshot.add({
      timestamp: 0,
      key: 'a',
      snapshot: { id: 'x' as never },
      sourceUrl: 'https://files.test/s/story.mvsj',
    });
    const ctx = { engine: q.host.engine, models: q.models };
    expect(addressOf(ctx, '../a.mp3')).toBe('https://files.test/a.mp3');
    expect(addressOf(ctx, 'https://other.test/a.mp3')).toBe('https://other.test/a.mp3');
    expect(q.models.snapshots.hasPicture('a.png')).toBe(false);
  });
});

/** A PNG's first bytes: what says its size. */
const pngOf = (width: number, height: number) => {
  const out = new Uint8Array(33);
  out.set([0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a, 0, 0, 0, 13, 0x49, 0x48, 0x44, 0x52]);
  new DataView(out.buffer).setUint32(16, width);
  new DataView(out.buffer).setUint32(20, height);
  return out;
};

describe('a story and the page that tells it', () => {
  const titled = (title: string | undefined, keys = ['a', 'b']) => {
    const s = JSON.parse(story('fixture:1cbs_full.bcif', keys));
    return JSON.stringify({ ...s, metadata: { ...Metadata, ...(title === undefined ? {} : { title }) } });
  };

  it("has the document's name; steps added keep it, another story takes it away, a session has its story's", async () => {
    const q = await make();
    const { snapshots } = q.models;
    expect(snapshots.title.value).toBeUndefined();
    await value(q.api.data.loadMvs({ data: titled(' How it\u202e binds ') }));
    expect(snapshots.title.value).toBe('How it binds');
    await value(q.api.data.loadMvs({ data: titled('Another', ['c']), snapshots: 'append' }));
    expect(snapshots.title.value).toBe('How it binds');
    await value(q.api.data.loadMvs({ data: titled(undefined) }));
    expect(snapshots.title.value).toBeUndefined();
    await value(q.api.data.loadMvs({ data: titled('Third') }));
    const saved = await value<{ bytes: Uint8Array }>(q.api.session.save({ form: 'archive' }));
    await value(q.api.session.open({ file: { name: 'a.molsx', bytes: saved.bytes } }));
    expect(snapshots.title.value).toBe('Third');
  });

  it('a text of the story that is coming names the files of its own archive, not of the one shown', async () => {
    const q = await make();
    const pack = async (n: number) => {
      const bytes = Uint8Array.of(n);
      const files = { 'index.mvsj': new TextEncoder().encode(single('fixture:1cbs_full.bcif')), 'img/logo.png': bytes };
      return new Uint8Array(await q.host.engine.runTask(Zip(files)));
    };
    await value(q.api.data.loadMvs({ data: await pack(7) }));
    const seen: unknown[] = [];
    const ctx = { engine: q.host.engine, models: q.models } as never;
    q.models.snapshots.coming.subscribe((c) => {
      if (c) seen.push(...['img/logo.png', 'logo.png'].map((src) => heldLocation(ctx, src)));
    });
    await value(q.api.data.loadMvs({ data: await pack(8) }));
    const bytes = async (h: any) => (h instanceof File ? [...new Uint8Array(await h.arrayBuffer())] : await h.at);
    expect(await Promise.all(seen.map(bytes))).toEqual([[8], 'data:image/png;base64,CA==']);
    // (one given as data has no file of the story shown)
    seen.length = 0;
    await value(q.api.data.loadMvs({ data: single('fixture:1crn.cif', 'mmcif') }));
    expect(seen).toEqual([undefined, undefined]);
  });

  it('is told before its first scene is there (`coming`), and no more once it is, failed or was stopped', async () => {
    const q = await make();
    const { snapshots } = q.models;
    const heard: unknown[] = [];
    snapshots.coming.subscribe((c) =>
      heard.push(c && [c.title, c.first, c.steps.map((s) => s.key), snapshots.steps.value.length]),
    );
    await value(q.api.data.loadMvs({ data: titled(' One '), firstSnapshot: 'b' }));
    expect(heard).toEqual([undefined, ['One', 1, ['a', 'b'], 0], undefined]);
    expect(snapshots.steps.value).toHaveLength(2);
    // (a step with no key of its own is told, and asked for, by the one it gets)
    const bare = JSON.parse(titled('Bare'));
    for (const s of bare.snapshots) delete s.metadata.key;
    await value(q.api.data.loadMvs({ data: JSON.stringify(bare), firstSnapshot: 'step-2' }));
    expect(heard.splice(3)).toEqual([['Bare', 1, ['step-1', 'step-2'], 2], undefined]);
    expect(snapshots.current.value).toBe('step-2');
    // (two steps written under one key are two steps: the second is reached)
    for (const s of bare.snapshots) s.metadata.key = 'same';
    await value(q.api.data.loadMvs({ data: JSON.stringify(bare) }));
    expect(heard.splice(3)).toEqual([['Bare', 0, ['same', 'same-2'], 2], undefined]);
    await value(q.commands.run('snapshot.next', {}));
    expect(snapshots.current.value).toBe('same-2');
    await value(q.api.data.loadMvs({ data: titled('One') }));
    heard.splice(3);
    // (added to it, a story is not what is told next)
    await value(q.api.data.loadMvs({ data: titled('Two', ['c']), snapshots: 'append' }));
    expect(heard).toHaveLength(3);
    const lost = titled('Three').replaceAll('1cbs_full.bcif', 'none.bcif');
    expect((await q.api.data.loadMvs({ data: lost })).ok).toBe(false);
    expect(heard.slice(3)).toEqual([['Three', 0, ['a', 'b'], 3], undefined]);
  });

  it('`partial`: a file that cannot be read is an issue, the rest of the scene and the story are there', async () => {
    const q = await make();
    const doc = JSON.parse(titled('One'));
    const lost = tree('fixture:none.bcif', 'bcif').children[0];
    doc.snapshots[0].root.children.push(lost);
    const data = JSON.stringify(doc);
    expect((await q.api.data.loadMvs({ data })).ok).toBe(false);
    expect(q.models.snapshots.steps.value).toHaveLength(0);
    const r = await value<LoadMvsResult>(q.api.data.loadMvs({ data, partial: true }));
    expect(r.issues.map((i) => i.code)).toEqual(['struct.mvs.node-failed']);
    expect(r.issues[0].message).toContain('none.bcif');
    expect(r.structures).toHaveLength(1);
    expect(q.models.snapshots.steps.value).toHaveLength(2);
    const missing = () => q.models.snapshots.missing.value.map((m) => m.what);
    expect(missing()).toEqual(['none.bcif']);
    await value(q.commands.run('snapshot.apply', { key: 'b' }));
    expect(missing()).toEqual([]);
    await value(q.commands.run('snapshot.apply', { key: 'a' }));
    expect(missing()).toEqual(['none.bcif']);
  });

  it("a step that names no background has the page's (`background`), else white; one that does keeps its own", async () => {
    const q = await make();
    const doc = JSON.parse(titled('One'));
    doc.snapshots[1].root.children.push({ kind: 'canvas', params: { background_color: 'black' } });
    const data = JSON.stringify(doc);
    const colors = () =>
      q.host.engine.managers.snapshot.state.entries
        .toArray()
        .map((e) => (e.snapshot.canvas3d?.props as any).renderer.backgroundColor);
    await value(q.api.data.loadMvs({ data }));
    expect(colors()).toEqual([0xffffff, 0]);
    await value(q.api.data.loadMvs({ data, background: 0x121419 }));
    expect(colors()).toEqual([0x121419, 0]);
  });

  it('answers the document as it came, for a Download', async () => {
    const q = await make();
    const data = titled('One');
    const text = await value<LoadMvsResult>(q.api.data.loadMvs({ data }));
    expect(text.file!().name).toBe('story.mvsj');
    expect(await text.file!().text()).toBe(data);
    const named = { name: 'kinase.mvsj', bytes: new TextEncoder().encode(data) };
    expect((await value<LoadMvsResult>(q.api.data.loadMvs({ file: named }))).file!().name).toBe('kinase.mvsj');
  });

  it("shows an archive's own picture, and one on the web as a file's reads go", async () => {
    const q = await make({ security: { test: testSecurityDefaults() } });
    const { snapshots } = q.models;
    const png = pngOf(4, 3);
    const svg = new TextEncoder().encode('<svg xmlns="http://www.w3.org/2000/svg"/>');
    const index = new TextEncoder().encode(single('1crn.cif', 'mmcif'));
    const archive = await q.host.engine.runTask(
      Zip({
        'index.mvsj': index as Uint8Array<ArrayBuffer>,
        '1crn.cif': new Uint8Array(example('1crn.cif')),
        'fig.png': png,
        'fig.svg': svg as Uint8Array<ArrayBuffer>,
      }),
    );
    expect(snapshots.picture('fig.png', { held: true })).toBeUndefined();
    const r = await value<LoadMvsResult>(q.api.data.loadMvs({ data: new Uint8Array(archive) }));
    expect(r.file!()).toMatchObject({ name: 'story.mvsx', type: 'application/zip' });
    const { blob, pixels } = await snapshots.picture('fig.png', { held: true })!;
    expect(new Uint8Array(await blob.arrayBuffer())).toEqual(png);
    expect([blob.type, pixels]).toEqual(['image/png', 12]);
    expect((await snapshots.picture('fig.svg')!).blob.type).toBe('image/svg+xml');
    // nothing is asked of an address without the policy's reading, and with it a private host's is refused
    expect(snapshots.picture('https://files.test/a.png', { held: true })).toBeUndefined();
    for (const src of ['http://127.0.0.1/a.png', 'https://files.test/a.png'])
      await expect(snapshots.picture(src), src).rejects.toThrow();
  });

  it('a first step that shows nothing is a step: its text, the steps after it, its occurrence', async () => {
    const q = await make();
    const { snapshots } = q.models;
    const s = JSON.parse(titled('Words first'));
    s.snapshots[0] = { root: { kind: 'root' }, metadata: { title: 'Welcome', description: 'Read this' } };
    const applied: string[] = [];
    q.on('snapshot', (e) => void applied.push(`${e.kind} ${e.key}`));
    await value(q.api.data.loadMvs({ data: JSON.stringify(s) }));
    expect(snapshots.steps.value.map((x) => [x.title, x.description])).toEqual([
      ['Welcome', 'Read this'],
      ['B', ''],
    ]);
    expect(snapshots.current.value).toBe(snapshots.steps.value[0].key);
    expect(applied).toEqual([`applied ${snapshots.steps.value[0].key}`]);
  });

  it("the first step's sound stands ready, paused; the next one's plays", async () => {
    const calls: string[] = [];
    const media: StructMediaPort = {
      open() {
        calls.push('open');
        return {
          play: async () => void calls.push('play'),
          pause: () => void calls.push('pause'),
          onState: () => () => {},
          dispose: () => void calls.push('dispose'),
        };
      },
    };
    const q = await make(undefined, media);
    const { audio, snapshots } = q.models;
    const src = 'fixture:AudioMOM1_C.mp3';
    const s = JSON.parse(titled('With sound'));
    for (const x of s.snapshots) x.root.custom = { molstar_on_load_markdown_commands: { 'play-audio': src } };
    s.snapshots[1].root.custom.molstar_on_load_markdown_commands['play-audio'] = `${src}?2`;
    await value(q.api.data.loadMvs({ data: JSON.stringify(s) }));
    await vi.waitFor(() => expect(calls).toEqual(['open']));
    expect(audio.state.value).toBe('paused');
    expect(audio.src.value).toBe(src);
    await value(q.commands.run('snapshot.next', {}));
    expect(audio.state.value).toBe('playing');
    expect(snapshots.current.value).toBe('b');
    expect(calls).toEqual(['open', 'dispose', 'open', 'play']);
  });

  it('no step moves the story on by its own load: the first one, or any after it', async () => {
    const q = await make();
    const { snapshots } = q.models;
    const data = (onLoad: Record<string, unknown>) => {
      const s = JSON.parse(titled('Restless', ['a', 'b', 'c']));
      for (const x of s.snapshots) x.root.custom = { molstar_on_load_markdown_commands: onLoad };
      return JSON.stringify(s);
    };
    const said = () => q.models.log.entries.value.filter((e) => e.code === 'struct.snapshot.on-load-failed').length;
    const all = ['next-snapshot', 'play-snapshots', 'play-transition', 'apply-snapshot'];
    for (const command of all) {
      const before = said();
      await value(q.api.data.loadMvs({ data: data({ [command]: command === 'apply-snapshot' ? 'b' : '' }) }));
      await q.settle();
      expect([command, snapshots.current.value, snapshots.playing.value]).toEqual([command, 'a', false]);
      expect(said()).toBeGreaterThan(before);
      await value(q.commands.run('snapshot.next', {}));
      await q.settle();
      expect([command, snapshots.current.value]).toEqual([command, 'b']);
    }
  });

  it("the first step's commands run once the load is over, which does not wait for them", async () => {
    const q = await make(undefined, {
      open: () => ({ play: async () => {}, pause() {}, onState: () => () => {}, dispose() {} }),
    });
    const s = JSON.parse(titled('Silent'));
    s.snapshots[0].root.custom = { molstar_on_load_markdown_commands: { 'dispose-audio': '' } };
    const ran: string[] = [];
    q.on('command', (e) => void ran.push(e.id));
    await value(q.api.data.loadMvs({ data: JSON.stringify(s) }));
    await q.settle();
    expect(ran).toEqual(['data.load-mvs', 'audio.close']);
  });

  it('a Download has the bytes as they were, under a name that reads as it is', async () => {
    const q = await make();
    const data = titled('One');
    const bytes = new TextEncoder().encode(data);
    const r = await value<LoadMvsResult>(q.api.data.loadMvs({ data: bytes }));
    bytes.fill(0);
    expect(await r.file!().text()).toBe(data);
    const file = { name: 'a\u202egnp.\u200fexe.mvsj', bytes: new TextEncoder().encode(data) };
    expect((await value<LoadMvsResult>(q.api.data.loadMvs({ file }))).file!().name).toBe('agnp.exe.mvsj');
  });

  it('a picture is one by its bytes, within a size; why not is said to the reader', async () => {
    const q = await make({ markdown: { maxImageBytes: 2048, maxImagePixels: 1_000_000 } });
    const { snapshots } = q.models;
    const uri = (bytes: Uint8Array | string, type = 'image/png') =>
      `data:${type};base64,${Buffer.from(bytes).toString('base64')}`;
    const why = async (src: string) => {
      try {
        await snapshots.picture(src);
        return 'shown';
      } catch (e) {
        return (e as Error).message;
      }
    };
    expect((await snapshots.picture(uri(pngOf(10, 10)), { held: true })!).pixels).toBe(100);
    const doctype = '<?xml version="1.0"?>\n<!-- made -->\n<!DOCTYPE svg PUBLIC "a" "b">\n<svg/>';
    expect((await snapshots.picture(uri(doctype, 'text/html'))!).blob.type).toBe('image/svg+xml');
    expect(await why(uri('<html><script>1</script></html>'))).toBe('It is not a picture this viewer shows');
    expect(await why(uri(pngOf(15_000, 15_000)))).toBe('Its 15000 × 15000 pixels are more than this viewer shows');
    // a drawing by what it unfolds to, and by the rasters in it
    const ns = 'xmlns="http://www.w3.org/2000/svg"';
    const steps = [0, 1, 2, 3, 4, 5, 6].map(
      (i) => `<g id="l${i}">${(i ? `<use href="#l${i - 1}"/>` : '<path/>').repeat(10)}</g>`,
    );
    expect(await why(uri(`<svg ${ns}>${steps.join('')}</svg>`))).toBe('It draws more than this viewer shows');
    const raster = `<image href="${uri(pngOf(3000, 1000))}"/>`;
    expect(await why(uri(`<svg ${ns}>${raster}</svg>`))).toBe('Its 3000000 pixels are more than this viewer shows');
    expect((await snapshots.picture(uri(`<svg ${ns}><image href="${uri(pngOf(30, 10))}"/></svg>`))!).pixels).toBe(300);
    expect(await why(uri(`<svg ${ns}><g></svg>`))).toBe('It is not a drawing this viewer can judge');
    expect(await why(uri(new Uint8Array(3000)))).toBe('It is larger than the 2 KB this viewer reads');
    expect(await why('data:image/png;base64,%%%')).toBe('It is malformed');
    expect(await why('http://localhost/a.png')).toBe('This viewer does not read pictures from localhost');
    // (a fixture larger than the bound: the bound asked for, not the policy's)
    expect(await why('fixture:1crn.cif')).toBe('It is larger than the 2 KB this viewer reads');
    expect(await why('fixture:none.png')).toBe(
      'Its server did not give it: not there, sent on to another address, or not for this page to read',
    );
  });
});

it('a link’s refs are the names of the file’s nodes: a component, what is drawn of one, a structure', async () => {
  const q = await make(hosts(true));
  const root = tree('https://files.test/1cbs_full.bcif', 'bcif') as any;
  const structure = root.children[0].children[0].children[0];
  structure.ref = 'whole';
  structure.children[0].ref = 'chain';
  structure.children[0].children[0].ref = 'ribbon';
  root.children[0].ref = 'file';
  const data = JSON.stringify({ metadata: Metadata, root });
  expect(await q.commands.run('data.load-mvs', { data })).toMatchObject({ ok: true });
  const { scene, snapshots } = q.models;
  const kinds = (name: string) => snapshots.placesOf(name).map((id) => scene.get(id)?.kind);
  expect(kinds('whole')).toEqual(['structure']);
  expect(kinds('chain')).toEqual(['component']);
  // (a target names atoms: what is drawn is its component's)
  expect(snapshots.placesOf('ribbon')).toEqual(snapshots.placesOf('chain'));
  expect(snapshots.placesOf('nobody')).toEqual([]);
  const [id] = snapshots.placesOf('chain');
  expect(snapshots.placesOf(id)).toEqual([id]);
});
