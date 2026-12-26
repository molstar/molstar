/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { Bcif, Crn, type CuedAssets, cuedPlugin, mvsj, mvsx, structureNode } from '../../_test/cued-assets.js';
import type { StructPluginInternals } from '../../plugin.js';

// What undo, redo and a failed run's rollback read again (plugin › History › Reads of a restore), and what a stop ends
// (plugin › Commands › Runner). A file may read no host here: only who loaded it may.

let p: StructPluginInternals;
let assets: CuedAssets;
afterEach(() => p?.dispose());
const make = async (options?: Parameters<typeof cuedPlugin>[0]) => {
  ({ p, assets } = await cuedPlugin(options));
};
const run = async (id: string, args: object = {}, options?: object) => {
  const r = await p.commands.run(id as 'history.undo', args as never, options as never);
  await p.settle();
  return r as {
    ok: boolean;
    code?: string;
    message?: string;
    value?: any;
    detail?: { code?: string; data?: { notRestored?: string[] } };
  };
};
const done = async (id: string, args: object = {}) => {
  const r = await run(id, args);
  if (!r.ok) throw new Error(`${id}: ${r.message}`);
  return r;
};
const data = () => p.host.engine.state.data;
const structureCells = () =>
  [...data().cells.values()].filter((c) => c.obj && c.transform.transformer.id === 'ms-plugin.structure-from-model');
const structures = () => structureCells().length;
const failing = () => [...data().cells.values()].filter((c) => c.status === 'error').length;
const errors = () => p.models.log.entries.value.filter((e) => e.kind === 'error');
const issues = (code: string) => p.issues.value.filter((i) => i.code === code);
const download = () =>
  [...data().cells.values()].find((c) => c.transform.transformer.id === 'ms-plugin.download')!.transform;
const structure = () => structureCells()[0].transform.ref;

describe('a restore reads what its cells were let read', () => {
  it('a structure a person loaded and removed: undo, redo, undo', async () => {
    await make();
    await done('data.load-url', { url: Bcif });
    await done('structure.remove', { structure: structure() });
    for (const [id, n] of [
      ['history.undo', 1],
      ['history.redo', 0],
      ['history.undo', 1],
    ] as const) {
      const r = await done(id);
      expect([id, structures(), failing(), r.message]).toEqual([id, n, 0, expect.not.stringMatching(/brought/)]);
    }
    expect(p.issues.value).toEqual([]);
  });

  it('one whose download was renamed, which reads nothing', async () => {
    await make();
    await done('data.load-url', { url: Bcif });
    await done('state.update', { ref: download().ref, path: 'label', params: 'Mine' });
    expect(assets.reads).toHaveLength(1);
    await done('structure.remove', { structure: structure() });
    await done('history.undo');
    expect([structures(), failing()]).toEqual([1, 0]);
  });

  it('a run that fails puts back what a person loaded', async () => {
    await make({ file: ['files.test'] });
    await done('data.load-url', { url: Bcif });
    const r = await run('data.load-mvs', { data: mvsj(structureNode('https://files.test/none.cif')) });
    expect(r.ok).toBe(false);
    expect([structures(), failing()]).toEqual([1, 0]);
    expect(issues('struct.history.not-restored')).toEqual([]);
  });

  it('a download a script changed in place is not read at its new address', async () => {
    await make();
    await done('data.load-url', { url: Bcif });
    const t = download();
    await done('structure.remove', { structure: structure() });
    (t.params as { url: unknown }).url = Crn;
    const r = await done('history.undo');
    expect(assets.reads.map((x) => x.url)).toEqual([Bcif]);
    expect(r.message).toMatch(/Not brought back/);
  });

  it('a session opened is the file, whatever addresses it names', async () => {
    await make();
    await done('data.load-url', { url: Bcif });
    const saved = await done('session.save', { form: 'tree' });
    const r = await run('session.open', { data: saved.value.bytes });
    expect(r).toMatchObject({ ok: false, message: expect.stringMatching(/files\.test is not allowed/) });
    // what was there is back, read as who loaded it
    expect([structures(), assets.reads.length]).toEqual([1, 2]);
  });
});

describe('what could not be brought back is said', () => {
  it('undo and redo: ok, naming it, an issue; the next undo that reads it again is whole', async () => {
    await make();
    await done('data.load-url', { url: Bcif });
    await done('structure.remove', { structure: structure() });
    assets.cue = () => 'fail';
    const r = await done('history.undo');
    expect(r.message).toMatch(/^Undid Remove .*\. Not brought back: 1cbs_full\.bcif \(The server is down\)$/);
    expect(p.issues.value.at(-1)).toMatchObject({ code: 'struct.history.not-restored', severity: 'warning' });
    await done('history.redo');
    assets.cue = () => 'answer';
    expect((await done('history.undo')).message).not.toMatch(/brought/);
    expect(structures()).toBe(1);
  });

  it('a rollback: beside the error of the run that failed', async () => {
    await make({ file: ['files.test'] });
    await done('data.load-url', { url: Bcif });
    assets.cue = () => 'fail';
    const r = await run('data.load-mvs', { data: mvsj(structureNode(Crn)) });
    expect(r).toMatchObject({
      ok: false,
      detail: { code: 'struct.data.load-failed', data: { notRestored: ['1cbs_full.bcif'] } },
    });
    expect(r.message).toMatch(/server is down.*Not brought back: 1cbs_full\.bcif/s);
    expect(issues('struct.history.not-restored')).toHaveLength(1);
  });

  it('a group: its rollback', async () => {
    await make();
    await done('data.load-url', { url: Bcif });
    const r = await p.commands.group('Two things', async (scope) => {
      await scope.run('structure.remove', { structure: structure() } as never);
      assets.cue = () => 'fail';
      throw new Error('No');
    });
    expect(r.ok).toBe(false);
    expect(issues('struct.history.not-restored')).toHaveLength(1);
  });
});

describe("an archive's entries", () => {
  const pack = (color: string) => mvsx(mvsj(structureNode('a.cif', color)), { 'a.cif': '1crn.cif' });
  const held = () => p.host.engine.managers.asset.assets.filter((a) => a.tag === 'mvsx-file').length;

  it('undo goes past a second archive, and redo to it', async () => {
    await make();
    await done('data.load-mvs', { data: await pack('red') });
    await done('data.load-mvs', { data: await pack('blue') });
    for (const id of ['history.undo', 'history.redo', 'history.undo']) {
      await done(id);
      expect([structures(), failing()]).toEqual([1, 0]);
    }
    expect(held()).toBe(2);
  });

  it('go once neither the scene nor a step holds them', async () => {
    await make({ config: { history: { limit: 2 } } });
    await done('data.load-mvs', { data: await pack('red') });
    await done('data.load-mvs', { data: await pack('blue') });
    expect(held()).toBe(2);
    await done('session.clear', { confirm: true });
    await done('data.load-url', { url: Bcif });
    // the step before the clear holds the second one
    expect(held()).toBe(1);
    await done('data.load-url', { url: Crn });
    expect(held()).toBe(0);
  });

  it('over the bytes undo may hold, the oldest goes, said; the scene keeps its own', async () => {
    await make({ config: { history: { maxCheckpointBytes: 120_000 } } });
    await done('data.load-mvs', { data: await pack('red') });
    await done('data.load-mvs', { data: await pack('blue') });
    await done('data.load-mvs', { data: await pack('green') });
    await done('data.load-mvs', { data: await pack('white') });
    expect(p.issues.value).toEqual([expect.objectContaining({ code: 'struct.history.archive-dropped' })]);
    expect([structures(), failing()]).toEqual([1, 0]);
  });
});

describe('a stop ends the reads', () => {
  const page = { document: 'main' };
  for (const [name, id, args] of [
    ['data.load-url', 'data.load-url', { url: Crn }],
    ['data.load-mvs', 'data.load-mvs', { data: mvsj(structureNode(Crn)) }],
    ['a page', 'data.load-mvs', { data: mvsj(structureNode(Crn)), ...page }],
    ['data.load-mvs from an address', 'data.load-mvs', { url: 'https://files.test/x.mvsj' }],
  ] as const)
    for (const cue of ['hang', 'deaf'] as const)
      it(`${name}, ${cue}: what was there stays, no error, no Retry; the next run goes on`, async () => {
        await make({ file: ['files.test'] });
        await done('data.load-url', { url: Bcif });
        assets.cue = (url) => (url === Bcif ? 'answer' : cue);
        const stop = new AbortController();
        const running = run(id, args, { signal: stop.signal });
        await assets.asked(2);
        const next = run('data.load-url', { url: Bcif, copy: true });
        stop.abort();
        expect(await running).toMatchObject({ ok: false, code: 'aborted' });
        expect(await next).toMatchObject({ ok: true });
        expect([structures(), failing()]).toEqual([2, 0]);
        expect(errors()).toEqual([]);
        expect(p.issues.value).toEqual([]);
      });

  it('a run of a group: the group is taken back', async () => {
    await make();
    assets.cue = () => 'deaf';
    const stop = new AbortController();
    const g = p.commands.group('Load', (scope) => scope.run('data.load-url', { url: Crn }), undefined, {
      signal: stop.signal,
    });
    await assets.asked(1);
    stop.abort();
    expect(await g).toMatchObject({ ok: false, code: 'aborted' });
    expect(structures()).toBe(0);
    expect(errors()).toEqual([]);
  });

  it('the plugin disposed: every read, at once', async () => {
    await make();
    assets.cue = () => 'deaf';
    const r = run('data.load-url', { url: Crn }).catch(() => undefined);
    await assets.asked(1);
    await p.dispose();
    await r;
  });

  for (const id of ['history.undo', 'history.redo', 'history.go'] as const)
    it(`${id}: a Cancel ends its reads, the step is moved and what was stopped is said`, async () => {
      await make();
      await done('data.load-url', { url: Bcif });
      const [first] = p.models.history.steps.value;
      await done('structure.remove', { structure: structure() });
      if (id === 'history.redo') {
        // a redo that reads: the load itself, taken back
        await done('history.go', { step: 0 });
      }
      const before = assets.reads.length;
      assets.cue = () => 'deaf';
      const stop = new AbortController();
      const moving = run(id, id === 'history.go' ? { step: first.id } : {}, { signal: stop.signal });
      await assets.asked(before + 1);
      stop.abort();
      const r = await moving;
      expect(r).toMatchObject({ ok: true, message: expect.stringMatching(/Not brought back: 1cbs_full\.bcif/) });
      expect(errors()).toEqual([]);
      expect(p.models.history.canRedo.value).toBe(true);
      // whole: the other way and back reads it again
      assets.cue = () => 'answer';
      await done(id === 'history.redo' ? 'history.undo' : 'history.redo');
      await done(id === 'history.redo' ? 'history.redo' : 'history.undo');
      expect([structures(), failing()]).toEqual([1, 0]);
    });
});
