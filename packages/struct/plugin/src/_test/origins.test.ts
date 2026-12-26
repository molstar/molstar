/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { afterAll, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { State } from '@molstar/core/reactive';
import { Task } from '@molstar/core/task';
import { Asset, type AssetManager, DefaultAssetManager } from '@molstar/core/util/assets';
import type { DataType } from '@molstar/core/util/data-source';
import { Zip } from '@molstar/core/util/zip/zip';
import type { StructOrigin, StructCommand, StructCommandContext } from '../commands/types.js';
import { manualClock } from '../engine/ports.js';
import { Mvs } from '../features/mvs/index.js';
import { securityPartOf } from '../features/security/index.js';
import { Snapshots } from '../features/snapshots/index.js';
import { StateTree } from '../features/state-tree/index.js';
import { Volume } from '../features/volume/index.js';
import type { LoadResult } from '../load/types.js';
import { createStructPlugin, type StructPluginInternals } from '../plugin.js';
import { testSecurityDefaults } from '../security/policy.js';
import type { LazyStructExtension, StructExtension, StructFeature } from '../spec.js';
import { MinimalStructPluginSpec } from '../spec-minimal.js';
import { behavior } from './behaviors-fixture.js';

// The origin sweep (plugin › Security › Origins; slice-1's fold-back B2): every read path and every reaction is judged
// with the origin of the run that caused it, never the lane's or `host`. A row each: what causes the read, run as a
// person (the location is read) and as an origin that may not read it (refused), or, for a file's reads, as a person
// and still judged as the file's. A lane that adds a read path or a reaction adds its row here.

/** A host the person (and `host`, `script`) may read; `url`, `file` and `link` may not (the policy below). */
const Granted = 'https://files.test';
const Private = `${Granted}/x.cif`;
const Examples = new URL('../../../../../data/examples/', import.meta.url);

/** Serves `fixture:<name>` from the examples, records every read that got past the policy, serves nothing else. */
class SweepAssets extends DefaultAssetManager {
  readonly reads: string[] = [];
  /** The scope each read past the policy ran in (`runner.scope()`: what the policy judged a lane run's engine read by). */
  readonly scopes: { url: string; origin: string | undefined }[] = [];
  scope: () => string | undefined = () => undefined;
  /** The scope each read made by a run's own assets carried (`forScope`). */
  readonly carried: { url: string; origin: string }[] = [];

  override resolve<T extends DataType>(asset: Asset, type: T, options?: boolean | AssetManager.ResolveOptions) {
    if (!Asset.isUrl(asset)) return super.resolve(asset, type, options);
    const url = asset.url;
    this.reads.push(url);
    this.scopes.push({ url, origin: this.scope() });
    // an archive's entries: the engine's own manager serves them
    if (url.startsWith('arcp:')) return super.resolve(asset, type, options);
    if (url.startsWith('fixture:')) {
      const name = url.slice('fixture:'.length);
      return super.resolve(Asset.File(new File([readFileSync(new URL(name, Examples))], name)), type, options);
    }
    return Task.create(`Read ${url}`, async () => {
      throw new Error(`Not served: ${url}`);
    });
  }
}

/** What a read through a run's own assets came to: `refused` by the policy, `read` past it. */
async function readPrivate(assets: AssetManager | undefined): Promise<'refused' | 'read'> {
  try {
    await assets!.resolve(Asset.Url(Private), 'string').run();
    return 'read';
  } catch (e) {
    return (e as { code?: string }).code === 'struct.security.location-refused' ? 'refused' : 'read';
  }
}

/** A state a behavior follows, a command that sets it, and one that reads the private location (safe: links run it). */
const sweepState = new State(0);
const readCommand = (id: string): StructCommand<Record<string, never>, 'refused' | 'read'> => ({
  id,
  title: 'Read the private location',
  category: 'Sweep',
  effect: 'view',
  safe: true,
  run: async (_a, ctx: StructCommandContext) => ({ data: await readPrivate(ctx.assets), changed: false }),
});
const SweepFeature: StructFeature = {
  id: 'sweep',
  title: 'Sweep',
  models: () => ({ sweep: { value: sweepState } }),
  commands: () => [
    readCommand('sweep.read'),
    {
      id: 'sweep.set',
      title: 'Set the state',
      category: 'Sweep',
      effect: 'view',
      safe: true,
      run: async (args: { value: number }) => {
        sweepState.set(args.value);
        return { changed: true };
      },
    },
  ],
  // a state trigger's reaction: its run reads
  behaviors: [
    behavior('sweep.behavior.read-on-change', [{ state: 'sweep' as never }], (ctx) =>
      ctx.state(
        'sweep' as never,
        (m: { sweep: { value: State<number> } }) => m.sweep.value,
        (v) => v && void ctx.run('sweep.read' as never),
      ),
    ),
  ],
};

/** A lazy part whose command reads: its first call replays once the part loads. */
const lazySweep = (id: string): LazyStructExtension => ({
  id,
  title: 'Lazy sweep',
  stub: { commands: [{ id: `${id}.read`, title: 'Read lazily', category: 'Sweep' }] },
  load: async (): Promise<StructExtension> => ({
    id,
    title: 'Lazy sweep',
    commands: () => [readCommand(`${id}.read`)],
  }),
});

let p: StructPluginInternals;
let assets: SweepAssets;
/** Every refusal the policy reported (the log merges repeats; this counts each). */
const refused: string[] = [];
beforeAll(async () => {
  await import('../models/run-task.js');
  assets = new SweepAssets();
  const granted = testSecurityDefaults({ hosts: ['files.test'] });
  const spec = MinimalStructPluginSpec();
  p = (await createStructPlugin(
    {
      features: [...spec.features, Snapshots, Mvs, Volume, StateTree, SweepFeature],
      extensions: [lazySweep('lazy-url'), lazySweep('lazy-person')],
      config: {
        security: {
          host: 'test',
          test: { ...testSecurityDefaults(), person: granted.person, host: granted.host, script: granted.script },
        },
        volume: { streaming: { server: `${Granted}/ds` } },
      },
    },
    { assets: () => ({ manager: assets }), clock: manualClock() },
  )) as StructPluginInternals;
  assets.scope = () => p.runner.scope()?.origin;
  const judge = securityPartOf(p.config)!.assets!;
  const forScope = judge.forScope.bind(judge);
  judge.forScope = (scope) => {
    const scoped = forScope(scope);
    const resolve = scoped.resolve.bind(scoped);
    return Object.assign(Object.create(scoped) as AssetManager, {
      resolve: ((asset: Asset, ...rest: [never]) => {
        if (Asset.isUrl(asset)) assets.carried.push({ url: asset.url, origin: scope.origin });
        return resolve(asset, ...rest);
      }) as AssetManager['resolve'],
    });
  };
  const report = p.log.report.bind(p.log);
  p.log.report = (issue, context) => {
    if (issue.code === 'struct.security.location-refused') refused.push(issue.source ?? '');
    return report(issue, context);
  };
});
afterAll(() => p.dispose());
beforeEach(() => {
  assets.reads.length = 0;
  assets.scopes.length = 0;
  sweepState.set(0);
});

/** How `cause` came out for reads under `prefix`: read past the policy, refused by it, or neither (nothing read). */
async function judged(prefix: string, cause: () => Promise<unknown>): Promise<'read' | 'refused' | 'none'> {
  refused.length = 0;
  assets.reads.length = 0;
  const r = (await cause()) as { detail?: { code?: string } } | undefined;
  await p.settle({ frames: false });
  if (assets.reads.some((u) => u.startsWith(prefix))) return 'read';
  // a load judges its location before it starts: its refusal is the run's
  return refused.length || r?.detail?.code === 'struct.security.location-refused' ? 'refused' : 'none';
}

const run = (id: string, args: object, origin: StructOrigin) => p.commands.run(id as never, args as never, { origin });

const Metadata = { version: '1', timestamp: '2026-01-01T00:00:00Z' };
/** A MolViewSpec document reading one structure. */
const mvs = (url: string) =>
  JSON.stringify({
    metadata: Metadata,
    root: {
      kind: 'root',
      children: [
        {
          kind: 'download',
          params: { url },
          children: [
            {
              kind: 'parse',
              params: { format: 'mmcif' },
              children: [{ kind: 'structure', params: { type: 'model' } }],
            },
          ],
        },
      ],
    },
  });
const session = (url: string) =>
  JSON.stringify({
    kind: 'session',
    params: { version: '1.0.0' },
    children: [{ kind: 'data', children: [{ kind: 'download', id: 'dl', params: { url, isBinary: false } }] }],
  });

describe('every read path and reaction is judged with the origin of the run that caused it (B2)', () => {
  it('a load: its run’s origin', async () => {
    expect(await judged(Private, () => run('data.load-url', { url: Private }, 'person'))).toBe('read');
    expect(await judged(Private, () => run('data.load-url', { url: Private }, 'url'))).toBe('refused');
  });

  it('a file’s locations: the file’s, whoever opened it (a session, a MolViewSpec document)', async () => {
    expect(await judged(Private, () => run('session.open', { data: session(Private) }, 'person'))).toBe('refused');
    expect(await judged(Private, () => run('data.load-mvs', { data: mvs(Private) }, 'person'))).toBe('refused');
  });

  it('an archive’s entries: its own read as the file’s, a location past it refused', async () => {
    const zip = async (index: string, entries: Record<string, Uint8Array>) =>
      new Uint8Array(
        await p.host.engine.runTask(
          Zip({ 'index.mvsj': new TextEncoder().encode(index) as Uint8Array<ArrayBuffer>, ...entries } as never),
        ),
      );
    const cif = new Uint8Array(readFileSync(new URL('1crn.cif', Examples)));
    const own = await zip(mvs('1crn.cif'), { '1crn.cif': cif });
    expect(await judged('arcp:', () => run('data.load-mvs', { data: own }, 'person'))).toBe('read');
    // read in the file's scope, though a person loaded the archive (a person's own load reads as `person`)
    const arcp = assets.scopes.filter((r) => r.url.startsWith('arcp:'));
    expect(arcp.length).toBeGreaterThan(0);
    expect(new Set(arcp.map((r) => r.origin))).toEqual(new Set(['file']));
    assets.scopes.length = assets.carried.length = 0;
    await run('data.load-url', { url: 'fixture:1crn.cif' }, 'person');
    // read before the lane as who asked, then taken by the lane's cell, the run's own
    const of = (reads: readonly { url: string; origin: string | undefined }[]) =>
      reads.filter((r) => r.url === 'fixture:1crn.cif').map((r) => r.origin);
    expect(of(assets.carried)).toEqual(['person']);
    expect(of(assets.scopes).at(-1)).toBe('person');
    expect(p.models.scene.resolveStructures().refs.length).toBeGreaterThan(0);
    const past = await zip(mvs(Private), {});
    expect(await judged(Private, () => run('data.load-mvs', { data: past }, 'person'))).toBe('refused');
  });

  it('a state action (v5’s): only the person, the host and a script run one; what applies and the forms hide them', async () => {
    const args = { ref: 'root', action: 'Download File', params: { url: Private, format: 'mmcif' } };
    for (const origin of ['url', 'file', 'link'] as const) {
      expect(await judged(Private, () => run('state.run-action', args, origin))).toBe('none');
      // a link runs no commit at all (its safe flag); a URL's and a file's are refused by their origin
      const r = (await run('state.run-action', args, origin)) as { ok: boolean; detail?: { code: string } };
      expect(r.ok).toBe(false);
      expect(r.detail?.code).toBe(origin === 'link' ? 'struct.security.link-refused' : 'struct.data.origin-refused');
      expect(await run('state.applicable', { parent: 'root' }, origin)).toMatchObject({
        ok: true,
        value: { actions: [] },
      });
      expect(await run('state.read-params', { ref: 'root', action: 'Download File' }, origin)).toMatchObject({
        ok: false,
        detail: { code: 'struct.data.origin-refused' },
      });
    }
    expect(await judged(Private, () => run('state.run-action', args, 'person'))).toBe('read');
    const offered = await run('state.applicable', { parent: 'root' }, 'script');
    expect((offered as { value?: { actions: { name: string }[] } }).value!.actions.map((a) => a.name)).toContain(
      'Download File',
    );
  });

  it('a transformer added (state.apply): its read is judged by its run’s origin', async () => {
    const args = { parent: 'root', transformer: 'ms-plugin.download', params: { url: Private } };
    expect(await judged(Private, () => run('state.apply', args, 'person'))).toBe('read');
    expect(await judged(Private, () => run('state.apply', args, 'url'))).toBe('refused');
  });

  it('a behavior’s state trigger: the run that changed the state', async () => {
    expect(await judged(Private, () => run('sweep.set', { value: 1 }, 'person'))).toBe('read');
    expect(await judged(Private, () => run('sweep.set', { value: 2 }, 'url'))).toBe('refused');
    expect(await judged(Private, () => run('sweep.set', { value: 3 }, 'link'))).toBe('refused');
  });

  it('streaming: the origin that set it up', async () => {
    const loaded = await p.api.data.loadUrl({ url: 'fixture:1cbs_full.bcif' });
    if (!loaded.ok) throw new Error(loaded.message);
    const structure = (loaded.value as LoadResult).structures[0];
    const server = `${Granted}/ds`;
    expect(await judged(server, () => run('volume.set-streaming', { structure }, 'url'))).toBe('refused');
    expect(await judged(server, () => run('volume.set-streaming', { structure }, 'person'))).toBe('read');
  });

  it('a link’s commands: `link`, whoever followed it', async () => {
    expect(await judged(Private, () => run('sweep.read', {}, 'person'))).toBe('read');
    const followed = await run('snapshot.follow-link', { commands: { cmd: 'sweep.read' } }, 'person');
    expect(followed).toMatchObject({ ok: true, value: { ran: [{ id: 'sweep.read' }] } });
    expect(
      await judged(Private, () => run('snapshot.follow-link', { commands: { cmd: 'sweep.read' } }, 'person')),
    ).toBe('refused');
  });

  it('a lazy part’s call, replayed once it loads: the call’s origin', async () => {
    // each part's first call is the one replayed: a person's reads, a URL's is refused
    expect(await run('lazy-person.read', {}, 'person')).toMatchObject({ ok: true, value: 'read' });
    expect(await run('lazy-url.read', {}, 'url')).toMatchObject({ ok: true, value: 'refused' });
    // loaded: the calls after are the loaded command's own
    expect(await run('lazy-person.read', {}, 'url')).toMatchObject({ ok: true, value: 'refused' });
    expect(await run('lazy-url.read', {}, 'person')).toMatchObject({ ok: true, value: 'read' });
  });
});
