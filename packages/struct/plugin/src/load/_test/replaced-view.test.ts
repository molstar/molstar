/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import type { ManualClock } from '../../engine/ports.js';
import { standInCanvasHost } from '../../features/canvas/_test/stand-in.js';
import type { StructPlugin, StructPluginInternals } from '../../plugin.js';
import { asked, close, entry, makeFull, names, person, serve, server, steps, turn } from './held-server.js';

// What a scene replaced takes with it, its story and its view, comes back with it (plugin › History, A scene replaced).

beforeEach(serve);
afterEach(close);

/** A story whose steps show `file`, `bad` in the last; each step 100 ms. */
function story(title: string, count: number, file = '1crn.cif', last = file) {
  const step = (i: number) => ({
    kind: 'single',
    metadata: { key: `${title}-${i}`.toLowerCase(), title: `${title} ${i}`, linger_duration_ms: 100 },
    root: {
      kind: 'root',
      children: [
        {
          kind: 'download',
          params: { url: `https://a.test/${i === count - 1 ? last : file}` },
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
  return JSON.stringify({
    kind: 'multiple',
    metadata: { version: '1', timestamp: '', title },
    snapshots: Array.from({ length: count }, (_, i) => step(i)),
  });
}

const told = ({ models: { snapshots: s } }: StructPlugin) => ({
  steps: s.steps.value.map((x) => x.title),
  title: s.title.value,
  current: s.current.value,
});
const Old = { steps: ['Old 0', 'Old 1', 'Old 2'], title: 'Old', current: 'old-1' };
const New = { steps: ['New 0', 'New 1'], title: 'New', current: 'new-0' };
const None = { steps: [], title: undefined, current: undefined };
const load = (p: StructPlugin, name: string) =>
  p.commands.run('data.load-url', { url: `https://a.test/${name}` }, person);
const undo = (p: StructPlugin) => p.commands.run('history.undo', {}, person);
const redo = (p: StructPlugin) => p.commands.run('history.redo', {}, person);

async function withStories() {
  server.open = true;
  server.files.set('old.mvsj', story('Old', 3, '1cbs.cif'));
  server.files.set('new.mvsj', story('New', 2));
  server.files.set('failing.mvsj', story('Failing', 1, 'bad.cif'));
  return makeFull();
}
/** The old story at its second step. */
async function atOld() {
  const p = await withStories();
  expect(await load(p, 'old.mvsj')).toMatchObject({ ok: true });
  await p.commands.run('snapshot.next', {}, person);
  await p.settle();
  expect(told(p)).toEqual(Old);
  return p;
}

describe('the story of a scene replaced', () => {
  it('Undo brings the former one back, or none; Redo the new one, each at its step', async () => {
    const p = await atOld();
    await load(p, 'new.mvsj');
    expect(told(p)).toEqual(New);
    await p.commands.run('snapshot.next', {}, person);
    await undo(p);
    expect(told(p)).toEqual(Old);
    // its next step is its own
    await p.commands.run('snapshot.next', {}, person);
    expect(told(p).current).toBe('old-2');
    await p.commands.run('snapshot.previous', {}, person);
    await undo(p);
    expect(told(p)).toEqual(None);
    expect(names(p)).toEqual([]);
  });

  it('Redo brings the new one, where it was left', async () => {
    const p = await atOld();
    await load(p, 'new.mvsj');
    await p.commands.run('snapshot.next', {}, person);
    await undo(p);
    await redo(p);
    expect(told(p)).toEqual({ ...New, current: 'new-1' });
    await undo(p);
    expect(told(p)).toEqual(Old);
  });

  it('a session opened, and a cleared scene, take it and give it back the same; its pictures too', async () => {
    const p = await atOld();
    const image =
      'data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAAEAAAABCAYAAAAfFcSJAAAADUlEQVR42mP8z8BQDwAEhQGAhKmMIQAAAABJRU5ErkJggg==';
    await p.commands.run('snapshot.set-image', { key: 'old-0', image });
    const saved = await p.commands.run('session.save', {});
    if (!saved.ok) throw new Error(saved.message);
    server.files.set('y.molsx', (saved.value as { bytes: Uint8Array }).bytes);
    await load(p, 'new.mvsj');
    await load(p, 'y.molsx');
    expect(told(p).steps).toEqual(Old.steps);
    await undo(p);
    expect(told(p)).toEqual(New);
    await undo(p);
    expect(told(p)).toEqual(Old);
    expect(p.models.snapshots.image('old-0')).toBeInstanceOf(Blob);
    await p.commands.run('session.clear', { confirm: true });
    expect(told(p)).toEqual(None);
    await undo(p);
    expect(told(p)).toEqual(Old);
    expect(p.models.snapshots.image('old-0')).toBeInstanceOf(Blob);
  });

  it('an undo of another step leaves the story as it is', async () => {
    const p = await atOld();
    await entry(p, '1crn');
    await p.commands.run('snapshot.rename', { key: 'old-0', title: 'Renamed' });
    await undo(p);
    expect(told(p).steps).toEqual(['Renamed', 'Old 1', 'Old 2']);
  });

  it('a story that fails leaves the former one', async () => {
    const p = await atOld();
    const [before, shown] = [steps(p), names(p)];
    expect(await load(p, 'failing.mvsj')).toMatchObject({ ok: false });
    expect([told(p), steps(p), names(p)]).toEqual([Old, before, shown]);
    expect(await p.commands.run('snapshot.next', {}, person)).toMatchObject({ ok: true });
    expect(told(p).current).toBe('old-2');
  });

  it('one stopped while it builds leaves the former one', async () => {
    const p = await atOld();
    const before = steps(p);
    const run = load(p, 'new.mvsj');
    // the engine lists the new story before its scene is made
    const { snapshot } = (p as StructPluginInternals).host.engine.managers;
    let isListed = false;
    const stop = snapshot.events.changed.subscribe(() => {
      if (isListed || snapshot.state.entries.get(0)?.name !== 'New 0') return;
      isListed = true;
      for (const l of p.models.loads.state.value) p.models.loads.cancel(l.id);
    });
    expect(await run).toMatchObject({ ok: false });
    expect(isListed).toBe(true);
    stop.unsubscribe();
    await p.settle();
    expect([told(p), steps(p)]).toEqual([Old, before]);
  });
});

describe('a story that plays', () => {
  const playing = (p: StructPlugin) => p.models.snapshots.playing.value;
  /** The clock on past several steps. */
  const later = async (p: StructPlugin) => {
    for (let i = 0; i < 8; i++) {
      (p.host.clock as ManualClock).step(100);
      await turn();
    }
  };

  it('stops at Undo and at Redo, and shows nothing over what they brought', async () => {
    const p = await withStories();
    await entry(p, '1cbs');
    await load(p, 'new.mvsj');
    await p.commands.run('snapshot.play', {}, person);
    await later(p);
    expect(playing(p)).toBe(true);
    await undo(p);
    expect(playing(p)).toBe(false);
    await later(p);
    expect([names(p), told(p)]).toEqual([['1CBS'], None]);
    await redo(p);
    await p.commands.run('snapshot.play', {}, person);
    await undo(p);
    await later(p);
    expect([names(p), playing(p)]).toEqual([['1CBS'], false]);
  });

  it.each(['undo', 'redo', 'load'] as const)('a step still being read makes way for %s', async (what) => {
    const p = await withStories();
    server.files.set('new.mvsj', story('New', 2, '1crn.cif', 'slow.cif'));
    server.files.set('slow.cif', server.files.get('1crn.cif')!);
    await entry(p, '1cbs');
    await load(p, 'new.mvsj');
    if (what === 'redo') {
      await p.commands.run('camera.save-view' as 'history.undo', { name: 'A' } as never, person);
      await undo(p);
    }
    server.open = false;
    for (const name of server.files.keys()) if (name !== 'slow.cif') server.answer(name);
    const next = p.commands.run('snapshot.next', {}, person);
    await asked('slow.cif');
    const r = await (what === 'undo' ? undo(p) : what === 'redo' ? redo(p) : entry(p, '1grm', person));
    expect(r).toMatchObject({ ok: true });
    expect(await next).toMatchObject({ ok: true, result: { changed: false } });
    expect(server.aborted).toEqual(['slow.cif']);
    expect(names(p)).toEqual(what === 'undo' ? ['1CBS'] : what === 'redo' ? ['1CRN'] : ['1CRN', '1GRM']);
    expect(told(p)).toEqual(what === 'undo' ? None : New);
    expect(p.issues.value).toEqual([]);
  });

  it('stops before another is built', async () => {
    const p = await atOld();
    await p.commands.run('snapshot.play', {}, person);
    server.files.set('slow.cif', server.files.get('1crn.cif')!);
    server.files.set('slow.mvsj', story('New', 2, 'slow.cif'));
    await load(p, 'slow.mvsj');
    expect(playing(p)).toBe(false);
    await later(p);
    expect(told(p)).toEqual(New);
  });
});

describe('the view of a scene replaced', () => {
  const place = (canvas: ReturnType<typeof standInCanvasHost>) =>
    [...canvas.canvas3d.camera.getSnapshot().position].map((x) => Math.round(x));

  it('the camera is where it was just before, at Undo and at Redo; another step leaves it', async () => {
    const p = await withStories();
    const canvas = standInCanvasHost();
    await p.attachCanvas(canvas.host);
    const to = (position: number[]) => p.commands.run('camera.set', { camera: { position, target: [0, 0, 0] } });
    await entry(p, '1cbs');
    await to([10, 20, 30]);
    await load(p, 'new.mvsj');
    await to([40, 50, 60]);
    await undo(p);
    await p.settle();
    expect(place(canvas)).toEqual([10, 20, 30]);
    await to([11, 21, 31]);
    await redo(p);
    await p.settle();
    expect(place(canvas)).toEqual([40, 50, 60]);
    await undo(p);
    await p.settle();
    expect(place(canvas)).toEqual([11, 21, 31]);
    await undo(p);
    await p.settle();
    expect(place(canvas)).toEqual([11, 21, 31]);
  });

  it("the sequence's zoom is as it was just before", async () => {
    const p = await withStories();
    await entry(p, '1cbs');
    await p.models.sequence.make();
    await p.settle();
    const { view } = p.models.sequence.current!;
    const section = () => view.resolved.value!.sections[0].address;
    const shown = () => {
      const v = view.get(section())!;
      return [v.start, v.end].map((x) => Math.round(x));
    };
    view.setWidth(section(), 800);
    view.setRange(section(), 50, 79);
    const before = shown();
    expect(view.isFitted(section())).toBe(false);
    await load(p, 'new.mvsj');
    await p.settle();
    view.setWidth(section(), 800);
    await undo(p);
    await p.settle();
    view.setWidth(section(), 800);
    expect(p.models.sequence.state.structure.value).toBe(p.models.scene.roots.value[0].id);
    expect(shown()).toEqual(before);
  });
});

describe('a session whose data cannot be read', () => {
  /** 1CRN and `more` saved, then opened over 1CBS from a server that answers 1CRN's address with `answer`. */
  async function opened(answer: string | undefined, more?: string) {
    const p = await withStories();
    await entry(p, more ? `1crn ${more}` : '1crn');
    const saved = await p.commands.run('session.save', {});
    if (!saved.ok) throw new Error(saved.message);
    server.files.set('s.molsx', (saved.value as { bytes: Uint8Array }).bytes);
    await p.commands.run('session.clear', { confirm: true });
    await entry(p, '1cbs');
    if (answer === undefined) server.files.delete('1crn.cif');
    else server.files.set('1crn.cif', answer);
    const r = await load(p, 's.molsx');
    return { p, r };
  }

  it('says what is missing, not that it is loaded; Undo brings the scene back', async () => {
    const { p, r } = await opened(undefined, '1grm');
    expect(r).toMatchObject({
      ok: true,
      message: 'Opened s.molsx without 1CRN (Download failed with status code 404)',
      value: { missing: [{ what: '1CRN', isRead: true }] },
    });
    expect(names(p)).toEqual(['1GRM']);
    await undo(p);
    expect(names(p)).toEqual(['1CBS']);
  });

  it('says so over an empty scene too: an answer that is no structure', async () => {
    const { p, r } = await opened('<html>Not here</html>');
    expect(names(p)).toEqual(r.ok ? [] : ['1CBS']);
    expect(r.message).not.toMatch(/^Loaded/);
    expect(r.message).toMatch(/^(Opened s\.molsx without|Nothing in the session could be made)/);
  });

  it('one that cannot be made at all is a failure, and the scene and its story stay', async () => {
    const { p, r } = await opened(undefined);
    expect(r).toMatchObject({ ok: false, message: expect.stringMatching(/^Nothing in the session could be made/) });
    expect(names(p)).toEqual(['1CBS']);
  });
});
