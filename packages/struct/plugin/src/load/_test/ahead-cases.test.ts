/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A load under way (plugin › Loading): what a run reads after the loads it waits for, the names a load brings, an
// address in words, another scene, a stop that does not come.

import { SecurityRefusal } from '../../security/codes.js';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Structure } from '@molstar/model/model/structure';
import { until } from '@molstar/test-harness/wait';
import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import type { PreparedRun } from '../../commands/types.js';
import type { StructPlugin } from '../../plugin.js';
import type { SavedFile } from '../../session/index.js';
import type { LazyStructExtension, StructFeature } from '../../spec.js';
import {
  asked,
  close,
  entry,
  heldAssets,
  make,
  makeFull,
  names,
  person,
  rows,
  server,
  serve,
  steps,
  turn,
} from './held-server.js';

beforeEach(serve);
afterEach(close);

type Answer = { ok: boolean; code?: string; message?: string; value?: unknown; detail?: { code?: string } };
const run = (q: StructPlugin, id: string, args: object = {}, o: object = {}) =>
  q.commands.run(id as never, args as never, o as never) as Promise<Answer>;

/** A feature of one command. */
const command = (id: string, def: object): StructFeature =>
  ({
    id,
    title: id,
    commands: () => [{ id, title: 'Load', category: 'Test', effect: 'commit', run: async () => ({}), ...def }],
  }) as StructFeature;

/** Theme `sequence-id` reads a property that `attach` makes. */
async function withProperty(q: StructPlugin, attach: (structure: Structure) => void, work: () => Promise<void>) {
  const provider = (await q.models.themes.ensure('sequence-id')) as unknown as { ensureCustomProperties?: object };
  provider.ensureCustomProperties = {
    attach: async (_c: object, d: { structure: Structure }) => attach(d.structure),
    detach() {},
  };
  try {
    await work();
  } finally {
    delete provider.ensureCustomProperties;
  }
}

describe('what a run reads is read once what it waits for is there', () => {
  it('a color whose theme reads a property, right after its load', async () => {
    const q = await makeFull();
    const at: string[] = [];
    await withProperty(
      q,
      (s) => at.push(`${s.models[0].entryId} ${q.commands.running.value ? 'lane' : 'before'}`),
      async () => {
        void entry(q, '1cbs');
        const color = run(q, 'representation.color-by', { target: 'polymer', theme: 'sequence-id' });
        await asked('1cbs.cif');
        server.answer('1cbs.cif');
        expect(await color).toMatchObject({ ok: true });
        expect(at[0]).toBe('1CBS before');
        // with another there: the new one's too
        at.length = 0;
        void entry(q, '1crn');
        const next = run(q, 'representation.color-by', { target: 'polymer', theme: 'sequence-id' });
        await asked('1crn.cif');
        server.answer('1crn.cif');
        expect(await next).toMatchObject({ ok: true });
        expect(at.slice(0, 2)).toEqual(['1CBS before', '1CRN before']);
      },
    );
  });

  it('one refused, as its load did not land, has read nothing', async () => {
    let reads = 0;
    const before = async () => void reads++;
    const q = await make([command('test.reads', { needs: ['loaded-structure'], before })]);
    void entry(q, '9xyz');
    const r = run(q, 'test.reads');
    await asked('9xyz.cif');
    server.answer('9xyz.cif');
    expect(await r).toMatchObject({ ok: false, detail: { code: 'struct.load.missed' } });
    expect(reads).toBe(0);
  });

  it('a color stopped before its turn leaves the property as it was', async () => {
    const q = await makeFull();
    server.answer('1cbs.cif');
    await entry(q, '1cbs');
    const [ref] = q.models.scene.resolveStructures().refs;
    const store = () => q.models.scene.structureData(ref)!.currentPropertyData as Record<string, { props: object }>;
    let n = 0;
    const attach = (s: Structure) => {
      (s.currentPropertyData as Record<string, object>).test = { props: { n }, data: { value: n } };
    };
    await withProperty(q, attach, async () => {
      const color = (as: number, o: object = {}) => {
        n = as;
        return run(q, 'representation.color-by', { target: 'polymer', theme: 'sequence-id' }, o);
      };
      expect(await color(1)).toMatchObject({ ok: true });
      let go!: () => void;
      const lane = q.commands.group('G', () => new Promise<void>((r) => (go = r)));
      await until(() => !!go);
      const stop = new AbortController();
      const r = color(2, { signal: stop.signal });
      await turn();
      // (what is drawn meanwhile reads it as it was)
      expect(store().test.props).toEqual({ n: 1 });
      stop.abort();
      go();
      await lane;
      expect((await r).ok).toBe(false);
      expect(store().test.props).toEqual({ n: 1 });
      await color(3);
      expect(store().test.props).toEqual({ n: 3 });
    });
  });
});

describe('an address in words', () => {
  it.each([
    ['https://user:PASS@a.test/?code=SECRET', 'a.test/?…'],
    ['https://user:PASS@a.test/x/1crn.cif?token=SECRET', '1crn.cif'],
    ['data:text/plain,SECRET/PASS', 'pasted data'],
    ['user:PASS@a.test/?token=SECRET', 'File'],
  ])('%s: the row, the task, the answer, the Log and History say no secret', async (url, label) => {
    const q = await makeFull();
    const seen: string[] = [];
    const note = () =>
      void seen.push(JSON.stringify([q.models.loads.state.value, q.models.tasks.list.value.map((t) => t.label)]));
    q.models.loads.state.subscribe(note);
    q.models.tasks.list.subscribe(note);
    server.open = true;
    const load = await run(q, 'data.load-url', { url, format: 'mmcif' }, person);
    const down = await run(q, 'data.download', { url }, person);
    expect(q.models.loads.state.value.every((l) => l.label === label)).toBe(true);
    expect(seen.some((s) => s.includes(label))).toBe(true);
    const roots = q.models.scene.roots.value.map((n) => n.label);
    const cells = [...q.host.engine.state.data.cells.values()].map((c) => c.obj?.label);
    const said = JSON.stringify([
      seen,
      load.message,
      load.detail,
      down.message,
      down.detail,
      q.issues.value,
      steps(q),
      roots,
      cells,
    ]);
    expect(said).not.toMatch(/PASS|SECRET/);
  });
});

describe('another scene stops the loads asked for before it', () => {
  type Saved = { value: { name: string; bytes: Uint8Array } };

  it.each(['data.load-files', 'data.load-url'])('a session file by %s: at once', async (id) => {
    const q = await makeFull();
    server.answer('1cbs.cif');
    await entry(q, '1cbs');
    const { name, bytes } = ((await run(q, 'session.save', { form: 'archive' })) as unknown as Saved).value;
    const kept = `kept.${name.split('.').pop()}`;
    server.files.set(kept, bytes);
    server.answer(kept);
    const load = entry(q, '1crn', person);
    await asked('1crn.cif');
    const args = id === 'data.load-url' ? { url: `https://a.test/${kept}` } : { files: [{ name: kept, bytes }] };
    const opened = run(q, id, args, person);
    const later = entry(q, '1grm', person);
    expect(await opened).toMatchObject({ ok: true });
    expect(await load).toMatchObject({ ok: false, code: 'aborted' });
    server.answer('1grm.cif');
    expect((await later).ok).toBe(true);
    expect(names(q)).toEqual(['1CBS', '1GRM']);
  });

  it('a scene cleared by a page’s group; one taken back stops nothing', async () => {
    const q = await makeFull();
    server.answer('1cbs.cif');
    await entry(q, '1cbs');
    const load = entry(q, '1crn', person);
    await asked('1crn.cif');
    type Scope = { run(id: string, args: object): Promise<{ ok: boolean }> };
    const clear = (fail: boolean) =>
      q.commands.group('G', async (scope) => {
        await (scope as unknown as Scope).run('session.clear', { confirm: true });
        if (fail) throw new Error('no');
      });
    expect((await clear(true)).ok).toBe(false);
    await turn();
    expect(rows(q)).toEqual(['1CRN reading']);
    expect((await clear(false)).ok).toBe(true);
    expect(await load).toMatchObject({ ok: false, code: 'aborted' });
    expect(names(q)).toEqual([]);
  });

  it.each([
    ['snapshot.apply', { key: 'A' }],
    ['snapshot.next', {}],
    ['snapshot.follow-link', { snapshotKey: 'A' }],
    ['snapshot.play', { restart: true }],
  ])('a step shown by %s', async (id, args) => {
    const q = await makeFull();
    expect(await run(q, 'snapshot.add', { title: 'A' })).toMatchObject({ ok: true });
    expect(await run(q, 'snapshot.add', { title: 'B' })).toMatchObject({ ok: true });
    const load = entry(q, '1crn', person);
    await asked('1crn.cif');
    const [{ key }] = q.models.snapshots.steps.value;
    const given = Object.fromEntries(Object.entries(args).map(([k, v]) => [k, v === 'A' ? key : v]));
    expect(await run(q, id, given)).toMatchObject({ ok: true });
    expect(await load).toMatchObject({ ok: false, code: 'aborted' });
    expect([names(q), rows(q)]).toEqual([[], []]);
  });

  it('a step the story plays on to', async () => {
    const q = await makeFull();
    await run(q, 'snapshot.add', { title: 'A' });
    await run(q, 'snapshot.add', { title: 'B' });
    expect((await run(q, 'snapshot.play', { restart: true, delayMs: 1e6 })).ok).toBe(true);
    const load = entry(q, '1crn', person);
    await asked('1crn.cif');
    expect(rows(q)).toEqual(['1CRN reading']);
    const { snapshots } = q.models as unknown as { snapshots: { playbackTick(t: number): void } };
    snapshots.playbackTick(0);
    snapshots.playbackTick(1e9);
    expect(await load).toMatchObject({ ok: false, code: 'aborted' });
  });
});

describe('a structure named that is on its way', () => {
  it.each([
    ['annotation.apply', { structure: '1cbs', id: 'uncertainty' }],
    ['annotation.apply', { structure: 'pdb_00001cbs', id: 'uncertainty' }],
    ['sequence.set-tracks', { structure: '1CBS', tracks: [] }],
  ])('%s %j waits for it, and for no other', async (id, args) => {
    const q = await makeFull();
    const load = entry(q, '1cbs');
    const other = entry(q, '1crn');
    let over = false;
    const r = run(q, id, args).then((x) => {
      over = true;
      return x;
    });
    await asked('1crn.cif');
    await turn();
    expect(over).toBe(false);
    server.answer('1cbs.cif');
    await load;
    expect(JSON.stringify(await r)).not.toContain('not-found');
    expect(rows(q)).toEqual(['1CRN reading']);
    server.answer('1crn.cif');
    await other;
  });

  it('a name nothing brings fails at once; an address by its file’s name', async () => {
    const q = await makeFull();
    void run(q, 'data.load-url', { url: 'https://a.test/1crn.cif', format: 'mmcif' });
    await asked('1crn.cif');
    expect((await run(q, 'annotation.apply', { structure: '9zzz', id: 'uncertainty' })).ok).toBe(false);
    expect(rows(q)).toEqual(['1crn.cif reading']);
    const r = run(q, 'annotation.apply', { structure: '1crn', id: 'uncertainty' });
    server.answer('1crn.cif');
    expect(await r).toMatchObject({ ok: true });
  });

  it('a lazy part’s command, its part not loaded yet', async () => {
    const params = () => ({ structure: PD.Text('') });
    const given: unknown[] = [];
    const q = await make([], [
      {
        id: 'late',
        title: 'Late',
        stub: { commands: [{ id: 'late.do', title: 'Do', category: 'Test', params }] },
        load: async () => ({
          ...command('late.do', { params, run: async (a: object) => ({ data: given.push(a) }) }),
          id: 'late',
        }),
      },
    ] as unknown as LazyStructExtension[]);
    void entry(q, '1crn');
    const r = run(q, 'late.do', { structure: '1crn' });
    expect((await run(q, 'late.do', { structure: '9zzz' })).ok).toBe(false);
    await asked('1crn.cif');
    server.answer('1crn.cif');
    expect(await r).toEqual(expect.objectContaining({ ok: true }));
    expect(given).toEqual([{ structure: q.models.scene.roots.value[0].id }]);
  });

  it('a press waits for its own load by name, also in a target', async () => {
    const q = await makeFull();
    server.answer('1cbs.cif');
    await entry(q, '1cbs', person);
    const load = entry(q, '1crn', person);
    await asked('1crn.cif');
    let over = false;
    const r = run(q, 'representation.color', { target: '/1crn//A', color: 'red' }, person).then((x) => {
      over = true;
      return x;
    });
    await turn();
    expect(over).toBe(false);
    server.answer('1crn.cif');
    await load;
    expect(await r).toMatchObject({ ok: true });
  });
});

describe('a load stopped', () => {
  const never = () => new Promise<never>(() => {});

  it('from a listener, as it is listed', async () => {
    const q = await make();
    const seen = new Set<number>();
    q.models.loads.state.subscribe((all) => {
      for (const l of all) if (!seen.has(l.id)) q.models.loads.cancel(seen.add(l.id) && l.id);
    });
    server.open = true;
    expect(await entry(q, '1crn')).toMatchObject({ ok: false, code: 'aborted' });
    expect([names(q), rows(q)]).toEqual([[], []]);
  });

  it('by Undo at any moment before it is built', async () => {
    const q = await make();
    server.answer('1cbs.cif');
    await entry(q, '1cbs');
    for (let n = 0; n < 40; n++) {
      server.shut('1crn.cif');
      const r = entry(q, '1crn', person);
      await until(() => server.waits('1crn.cif'));
      server.answer('1crn.cif');
      for (let i = 0; i < n * 4; i++) await Promise.resolve();
      if (rows(q).join().includes('building') || !rows(q).length) {
        await r;
        break;
      }
      const undone = await run(q, 'history.undo', {}, person);
      expect([n, undone.message, (await r).ok, names(q)]).toEqual([n, 'Stopped loading 1CRN', false, ['1CBS']]);
    }
  });

  it('says so at once; one whose work never ends is given up, holds nobody, nor the plugin’s end', async () => {
    const hangs = (id: string, def: object) => command(id, { loads: () => id, ...def });
    const again: PreparedRun = { again: never, dispose() {} };
    const q = await make([
      hangs('test.again', { before: async () => again }),
      hangs('test.lane', { run: never }),
      hangs('test.before', { before: never }),
    ]);
    for (const id of ['test.again', 'test.lane']) {
      const r = run(q, id, {}, person);
      await until(() => rows(q)[0] === `${id} building`);
      await turn();
      q.models.loads.cancel(q.models.loads.state.value[0].id);
      expect(rows(q)).toEqual([`${id} stopping`]);
      await until(() => q.models.tasks.list.value.some((t) => t.stopping));
      const later = entry(q, '1crn', person);
      server.answer('1crn.cif');
      expect(await r).toMatchObject({ ok: false, code: 'aborted' });
      expect((await later).ok).toBe(true);
      expect(rows(q)).toEqual([]);
      await run(q, 'history.undo');
    }
    void run(q, 'test.before', {}, person);
    void run(q, 'test.again', {}, person);
    await turn();
    const from = performance.now();
    await q.dispose();
    expect(performance.now() - from).toBeLessThan(3000);
    expect(heldAssets(q)).toEqual([]);
  }, 30_000);
});

describe('two loads of one name', () => {
  const both = async (q: StructPlugin, stopped: 0 | 1) => {
    const r = [entry(q, '1crn', { origin: 'script' }), entry(q, '1crn', { origin: 'script' })];
    await until(() => rows(q).length === 2);
    const edit = run(q, 'representation.color', { target: '1crn and chain A', color: 'red' }, { origin: 'script' });
    await turn();
    q.models.loads.cancel(q.models.loads.state.value[stopped].id);
    await r[stopped];
    return { r, edit };
  };

  it.each([0, 1] as const)(
    'the one at %i stopped, the other landed: an edit goes to the one there',
    async (stopped) => {
      const q = await makeFull();
      const { r, edit } = await both(q, stopped);
      server.answer('1crn.cif');
      expect(await r[1 - stopped]).toMatchObject({ ok: true });
      expect(await edit).toMatchObject({ ok: true, message: expect.stringMatching(/^Colored .*327 atoms/) });
    },
  );

  it('refused only when none landed', async () => {
    const q = await makeFull();
    const { r, edit } = await both(q, 0);
    q.models.loads.cancel(q.models.loads.state.value[0].id);
    await r[1];
    expect(await edit).toMatchObject({ ok: false, detail: { code: 'struct.load.missed' } });
  });
});

describe('an address with a password or a key', () => {
  const Address = 'https://user:PASS@other.test/1crn.cif?sig=SECRET';

  it('refused, is nowhere in the Log as it is', async () => {
    const q = await make();
    const r = await run(q, 'data.load-url', { url: Address, format: 'mmcif' }, person);
    expect(r).toMatchObject({ ok: false });
    q.models.log.flush();
    const said = q.models.log.entries.value.map((e) => [e.text, e.detail, e.source]);
    expect(said.length).toBeGreaterThan(0);
    expect(JSON.stringify([said, r.message, q.issues.value])).not.toMatch(/PASS|SECRET/);
    expect(JSON.stringify(said)).toContain('other.test');
  });

  it('in the detail of an error a command throws, is not in the Log', async () => {
    const refuses = command('test.refuses', {
      run: async () => {
        throw new SecurityRefusal('struct.security.location-refused', 'the host is not allowed', Address);
      },
    });
    const q = await make([refuses]);
    expect(await run(q, 'test.refuses', {}, person)).toMatchObject({ ok: false });
    q.models.log.flush();
    const [entry] = q.models.log.entries.value.filter((e) => e.kind === 'error');
    expect(entry.detail).toBe('https://other.test/1crn.cif?…');
    expect(entry.text).not.toMatch(/PASS|SECRET/);
  });

  it('of the private network, given by the person, is not read again from a session: the save says so', async () => {
    const q = await makeFull([], ['localhost:9443']);
    server.open = true;
    const load = (host: string) =>
      run(q, 'data.load-url', { url: `https://${host}/1crn.cif?token=SECRET`, format: 'mmcif' }, person);
    await load('a.test');
    const all = await run(q, 'session.save', { form: 'tree' });
    expect((all.value as SavedFile).issues.map((i) => i.code)).not.toContain('struct.session.not-read-again');
    expect(await load('localhost:9443')).toMatchObject({ ok: true });
    const saved = await run(q, 'session.save', { form: 'tree' });
    const { issues } = saved.value as SavedFile;
    expect(issues.map((i) => i.code)).toContain('struct.session.not-read-again');
    expect(issues.find((i) => i.code === 'struct.session.not-read-again')?.source).toBe('1crn.cif (2)');
    expect(saved.message).toContain('does not read 1crn.cif');
    expect(saved.message).not.toContain('SECRET');
  });

  it('with a key is saved as it is, and says so', async () => {
    const q = await makeFull();
    server.open = true;
    const load = (query: string) =>
      run(q, 'data.load-url', { url: `https://a.test/1crn.cif?${query}`, format: 'mmcif' }, person);
    expect(await load('token=SECRET')).toMatchObject({ ok: true });
    const saved = await run(q, 'session.save', { form: 'tree' });
    expect(new TextDecoder().decode((saved.value as { bytes: Uint8Array }).bytes)).toContain('1crn.cif?token=SECRET');
    expect(saved.message).toContain("holds an address with an access key ('token')");
    expect(q.issues.value.map((i) => i.code)).toContain('struct.session.access-key');
    await run(q, 'history.undo', {}, person);
    await load('q=a:b@c.d');
    const doubt = await run(q, 'session.save', { form: 'tree' });
    expect(doubt.message).toContain('may hold a password');
    expect(q.issues.value.map((i) => i.code)).toContain('struct.session.password-kept');
    await run(q, 'history.undo', {}, person);
    await load('author=x');
    expect((await run(q, 'session.save', { form: 'tree' })).message).not.toContain('access key');
  });
});
