/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { Asset, type AssetManager } from '@molstar/core/util/assets';
import { checkReadAs } from '../../features/mvs/index.js';
import { readRefusal } from '../../load/pipeline.js';
import type { StructPluginInternals } from '../../plugin.js';
import { testSecurityDefaults } from '../../security/policy.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import { recordingAssets, testStructPlugin } from '../../testing.js';
import type { RunScope, StructCommandContext, StructOrigin, StructRunOptions } from '../types.js';

// Every way to make a run × everything that asks who made it (plugin › Commands › Runner, An inner run). A row a way, a
// column a reader: a new one of either adds itself here.

type Answer = { ok: boolean; message?: string };
type Asked = { origin?: StructOrigin; scope?: RunScope };
type Run = (id: string, args: object, o?: object) => Promise<Answer>;
type G = {
  run: Run;
  signal: AbortSignal;
  group: (l: string, f: (g: G) => Promise<Answer>, o?: object) => Promise<Answer>;
};
type Group = (l: string, f: (g: G) => Promise<Answer>, hooks: undefined, o: object) => Promise<Answer>;

const Private = 'https://192.168.0.1/x.cif';
/** What the last probe found, and what its `before` and `again` did, for a command that has them. */
type Found = { options: string; readAs: string; address: string; assets: string; at: string };
let found: (Found & { before?: Found; again?: Found }) | undefined;
/** What a composing command makes, given the signals it has: its options' and its own argument. */
let compose: (own: AbortSignal, given: AbortSignal) => Promise<Answer> = async () => ({ ok: true });
let run: Run;
let group: Group;
let narrow: StructFeatureContext['runs']['narrow'];

const attempt = async (work: () => unknown) => {
  try {
    await work();
    return 'yes';
  } catch (e) {
    return (e as { code?: string }).code?.replace(/^struct\.\w+\./, '') ?? 'yes';
  }
};

const rights: StructFeature = {
  id: 'rights',
  title: 'Rights',
  commands: (ctx: StructFeatureContext) => {
    ({ run, group } = ctx.commands as unknown as { run: Run; group: Group });
    narrow = ctx.runs.narrow;
    const composing = (id: string, effect: string) => ({
      id,
      title: id,
      category: 'Test',
      effect,
      safe: true,
      run: async (_a: object, _c: unknown, signal: AbortSignal, o: StructRunOptions) => {
        const r = await compose(o.signal!, signal);
        if (!r.ok) throw new Error(r.message);
        return { changed: false };
      },
    });
    let early: Pick<NonNullable<typeof found>, 'before' | 'again'> = {};
    const read = async (options: StructRunOptions, assets: AssetManager | undefined): Promise<Found> => ({
      options: `${options.origin}/${options.scope?.origin}`,
      readAs: await attempt(() => checkReadAs({ readAs: 'person' } as never, options)),
      address: await attempt(() => {
        const refusal = readRefusal(ctx.config, options, Private);
        if (refusal) throw refusal;
      }),
      assets: await attempt(() => assets!.resolve(Asset.Url(Private), 'string').run()),
      at: `${options.origin}`,
    });
    const probe = async (options: StructRunOptions, assets: AssetManager | undefined) => {
      found = { ...(await read(options, assets)), ...early };
    };
    return [
      composing('t.commit', 'commit'),
      composing('t.view', 'view'),
      ...[true, false].flatMap((safe) =>
        ['commit', 'view', 'waiting'].map((kind) => ({
          id: `t.${safe ? 'safe' : 'unsafe'}-${kind}`,
          title: 'Probe',
          category: 'Test',
          effect: kind === 'view' ? 'view' : 'commit',
          safe,
          // what reads before it waits for the lane, and again after its run
          ...(kind === 'waiting'
            ? {
                before: async (_a: object, c: StructCommandContext, _s: AbortSignal, o: StructRunOptions) => {
                  early = { before: await read(o, c.assets) };
                  return {
                    dispose: () => void (early = {}),
                    again: async () => {
                      found = { ...found!, again: await read(o, c.assets) };
                      return false;
                    },
                  };
                },
              }
            : {}),
          run: async (_a: object, c: StructCommandContext, _s: AbortSignal, o: StructRunOptions) => {
            await probe(o, c.assets);
            return { changed: false };
          },
          dryRun: async (_a: object, c: StructCommandContext, _s: AbortSignal, o: StructRunOptions) => {
            await probe(o, c.assets);
            return {};
          },
        })),
      ),
    ] as never;
  },
};

/** Each way in: `id` made by who asked (`by`), itself asking for `inner`. */
const Ways: Record<string, (id: string, by: Asked, inner: Asked) => Promise<Answer>> = {
  run: (id, by) => run(id, {}, by),
  'dry run': (id, by) => run(id, {}, { ...by, dryRun: true }),
  group: (id, by, inner) => group('G', (g) => g.run(id, {}, inner), undefined, by),
  'a dry run in a group': (id, by, inner) =>
    group('G', (g) => g.run(id, {}, { ...inner, dryRun: true }), undefined, by),
  'a dry run by a group’s signal': (id, by, inner) =>
    group('G', (g) => run(id, {}, { ...inner, signal: g.signal, dryRun: true }), undefined, by),
  'group, its signal': (id, by, inner) => group('G', (g) => run(id, {}, { ...inner, signal: g.signal }), undefined, by),
  nested: (id, by, inner) => group('G', (g) => g.group('N', (n) => n.run(id, {}, inner), inner), undefined, by),
  'nested, its signal': (id, by, inner) =>
    group('G', (g) => g.group('N', (n) => run(id, {}, { ...inner, signal: n.signal }), inner), undefined, by),
  'group in a group by its signal': (id, by, inner) =>
    group(
      'G',
      (g) => group('N', (n) => n.run(id, {}, inner), undefined, { ...inner, signal: g.signal }),
      undefined,
      by,
    ),
  ...Object.fromEntries(
    ['commit', 'view'].flatMap((effect) => {
      const by =
        (work: (id: string, inner: Asked, own: AbortSignal, given: AbortSignal) => Promise<Answer>) =>
        (id: string, asked: Asked, inner: Asked) => {
          compose = (own, given) => work(id, inner, own, given);
          return run(`t.${effect}`, {}, asked);
        };
      return [
        [
          `joined by a ${effect}`,
          by((id, o, signal) => group('J', (g) => g.run(id, {}, o), undefined, { ...o, signal })),
        ],
        [
          `joined by a ${effect}, its signal`,
          by((id, o, signal) =>
            group('J', (g) => run(id, {}, { ...o, signal: g.signal }), undefined, { ...o, signal }),
          ),
        ],
      ];
    }),
  ),
  'a view run’s signal': (id, by, inner) => {
    compose = (signal) => run(id, {}, { ...inner, signal });
    return run('t.view', {}, by);
  },
  'a view run’s own signal': (id, by, inner) => {
    compose = (_own, signal) => run(id, {}, { ...inner, signal });
    return run('t.view', {}, by);
  },
};

describe('rights: every way in, every reader (plugin › Commands › Runner, An inner run)', () => {
  let p: StructPluginInternals;
  beforeAll(async () => {
    const { person, host, script } = testSecurityDefaults({ hosts: ['192.168.0.1'] });
    p = (await testStructPlugin({
      features: [rights],
      assets: recordingAssets(() => 'read'),
      config: { security: { host: 'test', test: { ...testSecurityDefaults(), person, host, script } } },
    })) as StructPluginInternals;
  });
  afterAll(() => p.dispose());

  const refused = { readAs: 'scope-widened', address: 'location-refused', assets: 'location-refused' };
  const allowed = { readAs: 'yes', address: 'yes', assets: 'yes' };
  const Rows = Object.keys(Ways).flatMap((way) =>
    ['commit', 'view', 'waiting'].map((effect) => [way, effect] as const),
  );
  // a command joined by a group runs its `before` nowhere: only a run of its own waits for the lane
  const early = new Set(['run']);

  it.each(Rows)('%s, a %s', async (way, effect) => {
    const go = async (safe: 'safe' | 'unsafe', by: Asked, inner: Asked = {}) => {
      found = undefined;
      const r = await Ways[way](`t.${safe}-${effect}`, by, inner);
      const { before, again, ...at } = (found ?? {}) as NonNullable<typeof found>;
      // what `before` and `again` read is what the run reads
      if (r.ok && effect === 'waiting' && early.has(way)) expect([before, again]).toEqual([at, at]);
      return { ok: r.ok, ...at };
    };
    const asks: Asked[] =
      way === 'run' || way === 'dry run' ? [{}] : [{}, { origin: 'person' }, { scope: { origin: 'host' } }];
    for (const inner of asks) {
      for (const origin of ['link', 'url', 'file'] as const)
        for (const by of [{ origin }, { scope: { origin } }])
          expect(await go('safe', by, inner), `${JSON.stringify(by)} › ${JSON.stringify(inner)}`).toMatchObject({
            ok: true,
            options: `${origin}/${origin}`,
            ...refused,
          });
      for (const by of [{ origin: 'link' }, { origin: 'link', scope: { origin: 'file' } }] as Asked[])
        expect(await go('unsafe', by, inner)).toEqual({ ok: false });
      expect(await go('safe', { origin: 'person' }, inner)).toMatchObject({ ok: true, ...allowed });
    }
    // no origin is a person's rights
    expect(await go('unsafe', {})).toMatchObject({ ok: true, options: 'undefined/person', ...allowed });
  });

  it('an open that reads as its file: what it runs meanwhile reads so too, and its group’s', async () => {
    const origins: (string | undefined)[] = [];
    const probe = async (work: () => Promise<Answer>) => {
      found = undefined;
      const r = await work();
      origins.push(r.ok ? found!.options : r.message);
      return r;
    };
    const ways = async (signal: AbortSignal) => {
      await probe(() => run('t.safe-view', {}, { signal }));
      await probe(() => group('J', (g) => g.run('t.safe-commit', {}), undefined, { signal }));
      return probe(() =>
        group('J', (g) => g.group('N', (n) => n.run('t.safe-view', {}), { origin: 'url' }), undefined, { signal }),
      );
    };
    compose = (signal) => narrow({ origin: 'file' }, () => ways(signal));
    for (const origin of ['person', 'url'] as const) {
      origins.length = 0;
      expect(await run('t.commit', {}, { origin })).toMatchObject({ ok: true });
      // in a group: the lane's scope is the group's, the open's run one derived from it
      expect(await group('G', (g) => g.run('t.commit', {}, { origin: 'url' }), undefined, { origin })).toMatchObject({
        ok: true,
      });
      expect(origins).toEqual(Array(6).fill('file/file'));
    }
  });
});
