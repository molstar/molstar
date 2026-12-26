/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Asset } from '@molstar/core/util/assets';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { PluginStateTransform, PluginStateObject as SO } from '@molstar/engine/state/objects';
import { afterAll, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { clearScene, load1cbs, type SceneTestPlugin } from '../../models/_test/scene-fixture.js';
import type { StructCommand } from '../../commands/types.js';
import type { StructFeature } from '../../spec.js';
import type { SavedFile, SessionOpenReport } from '../index.js';
import { SessionConfigDefaults } from '../types.js';
import { SessionWriter } from '../write.js';
import { sessionFeatures, sessionTestPlugin } from './fixture.js';

// An open's reads are judged as its file's (plugin › Session › Opening; plugin › Security › Files); a step shown
// replaces the data level without a history step (plugin › Session › Snapshots).
let p: SceneTestPlugin;
const seen: (string | undefined)[] = [];
const ScopeProbe = PluginStateTransform.BuiltIn({
  name: 'session-scope-probe',
  display: { name: 'Scope probe' },
  from: [],
  to: SO.Group,
  params: { label: PD.Text('') },
})({
  apply({ params }) {
    seen.push(p.plugin.runner.scope()?.origin);
    return new SO.Group({}, params);
  },
});
const ran: string[] = [];
/** A command that says whose run it is, then fails; `safe`: a link may run it. */
const probe = (id: string, safe: boolean): StructCommand => ({
  id,
  title: 'Probe',
  category: 'Host',
  effect: 'view',
  ...(safe ? { safe: true } : {}),
  params: () => ({}),
  async run(_args, _ctx, _signal, options) {
    ran.push(`${id} as ${options.origin}`);
    throw new Error('Nothing to show');
  },
});
const Probe: StructFeature = {
  id: 'probe',
  title: 'Probe',
  session: { transformers: [ScopeProbe] },
  commands: () => [probe('probe.show', true), probe('probe.write', false)],
};

beforeAll(async () => {
  p = await sessionTestPlugin({ features: [...sessionFeatures(), Probe] });
});
afterAll(() => p.dispose());
beforeEach(async () => {
  await p.run('session.clear', { confirm: true });
  await clearScene(p.engine);
  seen.length = 0;
});

const session = (...data: object[]) =>
  JSON.stringify({ kind: 'session', params: { version: '1.0.0' }, children: [{ kind: 'data', children: data }] });

describe("an open's reads are its file's", () => {
  it('every cell an open builds is built with the lane reading as `file`', async () => {
    await p.run('session.open', {
      data: session(
        { kind: 'session-scope-probe', id: 'a', params: { label: 'a' } },
        { kind: 'session-scope-probe', id: 'b', params: { label: 'b' } },
      ),
    });
    expect(seen).toEqual(['file', 'file']);
    // the lane's own scope again after the open
    expect(p.plugin.runner.scope()).toBeUndefined();
  });

  it('a plain-string URL to a private host is refused as a file read', async () => {
    const r = await p.run<SessionOpenReport>('session.open', {
      data: session(
        { kind: 'download', id: 'dl', params: { url: 'https://127.0.0.1/x.cif', isBinary: false } },
        { kind: 'create-group', id: 'g', params: { label: 'A' } },
      ),
    });
    const failed = r.data!.issues.find((i) => i.code === 'struct.session.cell-failed');
    expect(failed?.message).toContain('127.0.0.1 is on the private network');
    expect(r.data).toMatchObject({ cells: 1, placeholders: 1 });
  });

  it('a run narrows its reads, never widens them', async () => {
    await expect(p.plugin.runner.narrow({ origin: 'file' }, async () => 1)).rejects.toMatchObject({
      code: 'struct.command.scope-widened',
    });
  });
});

describe('a URL asset saved', () => {
  it('drops its request headers and body unless config.session.keepRequestHeaders, said once', async () => {
    const asset = Asset.Url('https://example.org/a.cif', { headers: { Authorization: 'x' }, body: 'q' });
    const w = new SessionWriter(SessionConfigDefaults().session);
    const id = w.engineAsset(asset);
    expect(w.assets.get(id)!.params).toEqual({ source: 'url', url: 'https://example.org/a.cif' });
    expect(w.issues.map((i) => i.code)).toContain('struct.session.request-dropped');
    const keep = new SessionWriter({ ...SessionConfigDefaults().session, keepRequestHeaders: true });
    expect(keep.assets.get(keep.engineAsset(asset))!.params).toMatchObject({
      headers: { Authorization: 'x' },
      body: 'q',
    });
  });

  it('a file read at save whose bytes another asset holds is a copy of it, held once', async () => {
    const w = new SessionWriter(SessionConfigDefaults().session);
    const bytes = new TextEncoder().encode('data_x');
    const a = w.engineAsset({ kind: 'file', id: 'f1', name: 'x.cif', file: new File([bytes], 'x.cif') });
    const b = w.engineAsset({ kind: 'file', id: 'f2', name: 'y.cif', file: new File([bytes], 'y.cif') });
    await w.done();
    expect(w.assets.get(b)!.params.copy).toBe(a);
    expect(w.assets.get(b)!.bytes).toBeUndefined();
  });
});

describe('a step shown replaces the data level', () => {
  it('no step, no effect warning, redo dropped; undo goes back to before the open, not further', async () => {
    const one = await load1cbs(p.engine);
    await p.run('snapshot.add', { title: 'shown' });
    await p.run('scene.set-visibility', { node: one.cartoon, visible: false });
    await p.run('snapshot.add', { title: 'hidden' });
    const file = (await p.run<SavedFile>('session.save')).data!;
    await p.run('session.clear', { confirm: true });
    await clearScene(p.engine);
    // a step to redo: the clear undone and kept on the redo list
    const history = p.models.history;
    const before = history.steps.value.length;
    await p.run('session.open', { file: { name: file.name, bytes: file.bytes } });
    expect(history.steps.value.length).toBe(before + 1);
    await p.run('history.undo');
    expect(p.engine.state.data.cells.size).toBe(1);
    await p.run('history.redo');
    expect(p.engine.state.data.cells.size).toBeGreaterThan(1);
    const warned = () => p.plugin.issues.value.filter((i) => i.code === 'struct.command.effect').length;
    const effects = warned();
    await p.run('snapshot.apply', { key: 'shown' });
    expect(warned()).toBe(effects);
    expect(history.steps.value.length).toBe(before + 1);
    // one undo restores the scene before the open, and nothing earlier is undone
    await p.run('history.undo');
    expect(p.engine.state.data.cells.size).toBe(1);
    expect(history.steps.value.length).toBe(before);
    // a step shown now replaces the data again: the open on the redo list would not redo onto it, so it goes
    expect(history.redoable.value.length).toBe(1);
    // (the story went with the scene that was opened)
    expect(p.models.snapshots.steps.value).toEqual([]);
    await p.run('snapshot.add', { title: 'hidden' });
    await p.run('snapshot.apply', { key: 'hidden' });
    expect(history.redoable.value.length).toBe(0);
    expect(history.steps.value.length).toBe(before);
  });

  it("a step's on-load commands run as `link`; one that fails is said", async () => {
    await load1cbs(p.engine);
    await p.run('snapshot.add', { title: 'a' });
    const { snapshot } = p.engine.managers.snapshot.state.entries.get(0)!;
    const failed = () => p.plugin.issues.value.filter((i) => i.code === 'struct.snapshot.on-load-failed');
    const show = () => p.run<{ onLoad: { id: string }[] }>('snapshot.apply', { key: 'a' });
    ran.length = 0;
    snapshot.onLoadMarkdownCommands = { cmd: 'probe.show' };
    expect((await show()).data!.onLoad.map((c) => c.id)).toEqual(['probe.show']);
    expect(ran).toEqual(['probe.show as link']);
    expect(failed().at(-1)?.message).toContain('Nothing to show');
    // one a link may not run is no command of it
    snapshot.onLoadMarkdownCommands = { cmd: 'probe.write' };
    expect((await show()).data!.onLoad).toEqual([]);
    // nor does a step move the story on by itself
    const before = failed().length;
    snapshot.onLoadMarkdownCommands = { 'next-snapshot': '1' };
    expect((await show()).data!.onLoad).toEqual([]);
    expect(failed().length).toBe(before + 1);
    expect(ran).toEqual(['probe.show as link']);
  });

  it('a step that fails to show stops playback, said', async () => {
    await load1cbs(p.engine);
    await p.run('snapshot.add', { title: 'a' });
    await p.run('snapshot.add', { title: 'b' });
    await p.run('snapshot.set-duration', { key: 'a', ms: 10 });
    await p.run('snapshot.play', { restart: true });
    // the next step's snapshot names a transformer nobody has: it cannot be shown
    const b = p.engine.managers.snapshot.state.entries.get(1)!;
    b.snapshot.data!.tree.transforms.push({
      parent: '-=root=-',
      transformer: 'nobody.at-all',
      params: {},
      ref: 'z',
      version: '',
    });
    const clock = p.plugin.host.clock as { step(ms: number): void };
    clock.step(16);
    clock.step(50);
    await p.settle();
    expect(p.models.snapshots.playing.value).toBe(false);
    expect(p.plugin.issues.value.map((i) => i.code)).toContain('struct.snapshot.apply-failed');
  });
});

describe('a story over an empty scene', () => {
  it('is listed, applied and cleared as any other', async () => {
    await p.run('snapshot.add', { title: 'Alone' });
    const { name, bytes } = (await p.run<SavedFile>('session.save', { form: 'archive' })).data!;
    const { steps } = p.models.snapshots;
    await p.run('session.clear', { confirm: true });
    expect(steps.value).toEqual([]);
    await p.run<SessionOpenReport>('session.open', { file: { name, bytes } });
    expect(steps.value.map((s) => s.key)).toEqual(['alone']);
    expect((await p.run('snapshot.apply', { key: 'alone' })).message).not.toContain('No steps');
  });
});
