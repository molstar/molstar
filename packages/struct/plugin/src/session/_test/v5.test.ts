/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import type { Node } from '@molstar/core/repr/tree';
import { afterAll, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { DefaultStructPluginConfig } from '../../config.js';
import { clearScene, load1cbs, type SceneTestPlugin } from '../../models/_test/scene-fixture.js';
import type { SessionOpenReport } from '../index.js';
import { readSession, sessionCodecs, translateV5 } from '../io.js';
import { MmcifProvider } from '@molstar/engine/state/formats/trajectory/mmcif';
import { builtInTransformers } from '../transformers.js';
import { sessionTestPlugin } from './fixture.js';

// The v5 translator (plugin › Session › v5): Mol* 5 sessions translated on open, what could not be said.
const molx = readFileSync(
  new URL('../../../../../engine/core/src/state/transforms/data/_test/v5-session.molx', import.meta.url),
);
const transformers = new Set([...builtInTransformers(), ...MmcifProvider.transformers!].map((t) => t.id));
let a: SceneTestPlugin;
let b: SceneTestPlugin;
beforeAll(async () => {
  a = await sessionTestPlugin();
  b = await sessionTestPlugin();
});
afterAll(async () => {
  await a.dispose();
  await b.dispose();
});
beforeEach(async () => {
  for (const p of [a, b]) {
    await p.run('session.clear', { confirm: true });
    await clearScene(p.engine);
  }
});

const level = (root: Node, kind: string) => root.children!.find((c) => c.kind === kind)!;
const NoView = { camera: false, canvas3d: false, canvas3dContext: false, durationInMs: undefined } as const;

describe('the v5 translator', () => {
  it('a v5 archive: URL assets read again, held files kept, unknown transformers dropped with their counts', async () => {
    const read = await readSession(new Uint8Array(molx), DefaultStructPluginConfig(), { transformers });
    if ('refused' in read) throw read.refused;
    const text = sessionCodecs.sexpr.print(read.root);
    // the base entry's cells; the root dropped as a node
    expect(text).not.toContain('build-in');
    const download = level(read.root, 'data').children!.find((n) => n.id === 'WBSRpHyem5a-MTj7mweiEQ')!;
    expect(download).toMatchObject({ kind: 'download', params: { isBinary: false, asResponse: false } });
    expect(text).toContain('(read-file r_-0h5qwGYl9PmGUOAWcc7EA');
    const assets = level(read.root, 'assets').children!.map((n) => n.params);
    expect(assets.filter((p) => p?.source === 'url').map((p) => p?.url)).toEqual([
      'https://example.org/a.cif',
      'https://example.org/b.pdb',
      'https://example.org/c.cif.gz',
    ]);
    expect(assets.find((p) => p?.name === 'd.cif')).toMatchObject({ source: 'file', held: true });
    expect(read.held.size).toBe(1);
    const issues = read.issues.map((i) => [i.code, i.message]);
    expect(issues).toContainEqual([
      'struct.session.v5.unknown-transformer',
      'Cells of transformers this composition lacks were dropped: ms-plugin.trajectory-from-pdb (1)',
    ]);
    expect(issues.map((i) => i[0])).toContain('struct.session.v5.dropped');
    expect(issues.map((i) => i[0])).toContain('struct.session.v5.unknown-transformer');
  });

  it('the same archive as a .molj: its file asset is missing, said once', () => {
    const t = translateV5(
      {
        entries: [
          {
            timestamp: 1,
            snapshot: {
              id: 's',
              data: {
                tree: {
                  transforms: [
                    { parent: '-=root=-', transformer: 'build-in.root', params: {}, ref: '-=root=-', version: '' },
                    {
                      parent: '-=root=-',
                      transformer: 'ms-plugin.read-file',
                      params: { file: { kind: 'file', id: 'F', name: 'd.cif' } },
                      ref: 'f',
                      version: '',
                    },
                  ],
                },
              },
              camera: { current: { position: [0, 0, 10] }, transitionStyle: 'instant' },
              canvas3dContext: { props: {} },
              canvas3d: { props: { notALookProp: 1 } },
              onLoadMarkdownCommands: { 'focus-refs': 'lig' },
              behaviour: {
                tree: {
                  transforms: [
                    { parent: '-=root=-', transformer: 'build-in.root', params: {}, ref: '-=root=-', version: '' },
                    { parent: '-=root=-', transformer: 'nobody.behavior', params: { x: 1 }, ref: 'b', version: '' },
                  ],
                },
              },
            },
          },
        ],
      },
      { transformers, commands: new Set(['snapshot.apply']) },
    );
    const codes = t.issues.map((i) => i.code);
    expect(codes).toContain('struct.session.v5.unknown-behavior');
    expect(codes).toContain('struct.session.v5.unknown-link');
    expect(t.issues.map((i) => i.message)).toContain(
      'Links and on-load commands this viewer cannot run stay text: focus.set',
    );
    expect(t.issues.map((i) => i.message)).toContain('Look settings this viewer lacks are dropped: notALookProp');
    expect(codes).toContain('struct.session.v5.missing-asset');
    expect(codes).toContain('struct.session.v5.partial-camera');
    expect(t.issues.find((i) => i.code === 'struct.session.v5.partial-camera')?.message).toBe(
      'The camera lacks mode, fov, up, target, radius: the defaults used',
    );
  });

  it('a v5 story opens: the base entry the scene, every entry a step (a patch over it), the current one current', async () => {
    const one = await load1cbs(a.engine);
    const base = a.engine.state.getSnapshot(NoView);
    await a.run('scene.set-visibility', { node: one.cartoon, visible: false });
    const hidden = a.engine.state.getSnapshot(NoView);
    const v5 = {
      timestamp: 1,
      version: '5.13.1',
      current: base.id,
      playback: { isPlaying: false, nextSnapshotDelayInMs: 900 },
      entries: [
        { timestamp: 1, snapshot: base, key: 'start', name: 'Start', description: 'See [the end](#end)' },
        { timestamp: 2, snapshot: hidden, name: 'Hidden' },
      ],
    };
    const r = await b.run<SessionOpenReport>('session.open', { data: JSON.stringify(v5) });
    expect(r.data).toMatchObject({ opened: true, placeholders: 0 });
    expect(b.engine.state.data.cells.get(one.cartoon)?.state.isHidden).toBeFalsy();
    const steps = b.models.snapshots.steps.value;
    expect(steps.map((s) => [s.key, s.title, s.form])).toEqual([
      ['start', 'Start', 'patch'],
      ['step-1', 'Hidden', 'patch'],
    ]);
    expect(b.models.snapshots.current.value).toBe('start');
    await b.run('snapshot.apply', { key: 'step-1' });
    expect(b.engine.state.data.cells.get(one.cartoon)?.state.isHidden).toBe(true);
    expect(b.engine.managers.snapshot.state.nextSnapshotDelayInMs).toBe(900);
  });

  it('extensions add translators by v5 transformer id: their cells become their kinds', () => {
    const t = translateV5(
      {
        data: {
          tree: {
            transforms: [
              { parent: '-=root=-', transformer: 'build-in.root', params: {}, ref: '-=root=-', version: '' },
              {
                parent: '-=root=-',
                transformer: 'ms-plugin.membrane-orientation-3d',
                params: { r: 1 },
                ref: 'm',
                version: '',
              },
            ],
          },
        },
      },
      {
        transformers,
        translators: [
          {
            v5: 'ms-plugin.membrane-orientation-3d',
            to: (cell, ctx) => ctx.node('anvil:membrane-orientation', cell.params),
          },
        ],
      },
    );
    expect(sessionCodecs.sexpr.print(level(t.session, 'data'))).toBe('(data (anvil:membrane-orientation m :r 1))');
    expect(t.issues).toEqual([]);
  });

  it('a cell’s version hash is never read: another one translates to the same session (EC-169)', () => {
    const snapshot = (version: string) => ({
      entries: [
        {
          timestamp: 1,
          snapshot: {
            id: 's',
            data: {
              tree: {
                transforms: [
                  { parent: '-=root=-', transformer: 'build-in.root', params: {}, ref: '-=root=-', version },
                  {
                    parent: '-=root=-',
                    transformer: 'ms-plugin.download',
                    params: { url: 'https://example.org/a.cif', isBinary: false },
                    ref: 'dl',
                    version,
                  },
                ],
              },
            },
            camera: { current: { position: [0, 0, 10] }, transitionStyle: 'instant' },
          },
        },
      ],
    });
    const options = { transformers, commands: new Set<string>() };
    const one = translateV5(snapshot('v-one') as never, options);
    const two = translateV5(snapshot('another-hash') as never, options);
    const none = translateV5(snapshot('') as never, options);
    expect(sessionCodecs.sexpr.print(level(one.session, 'data'))).toContain('download');
    expect(one.session).toEqual(two.session);
    expect(one.session).toEqual(none.session);
    expect(JSON.stringify(one.session)).not.toContain('v-one');
  });
});
