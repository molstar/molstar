/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin } from '@molstar/struct-plugin';
import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import { firstLine, type SnapshotsHost, SnapshotsPanelModel } from '../views/snapshots/snapshots-model.js';
import { defaultPlugin } from './fixture.js';

// The Snapshots tab's model in Node (viewer › Snapshots): the rows, what Add includes and the list's view kept in the
// `layout` store, the key checked as typed (EC-181) and renamed with its links, Remove with Restore for a while, the
// rows' menu, show for.

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await defaultPlugin();
});
afterAll(async () => {
  await plugin?.dispose();
});

/** A manual timer: `fire()` runs what is due. */
function manualTimers() {
  let next: (() => void) | undefined;
  return {
    timers: {
      setTimeout: (fn: () => void) => {
        next = fn;
        return 1;
      },
      clearTimeout: () => {
        next = undefined;
      },
    },
    fire: () => {
      const f = next;
      next = undefined;
      f?.();
    },
  };
}

const runs: { id: string; args: object }[] = [];
function model(extra: Partial<SnapshotsHost> = {}) {
  return new SnapshotsPanelModel({
    plugin,
    run: (id, args = {}) => {
      runs.push({ id, args });
      return (plugin.commands as unknown as { run(id: string, a: object): Promise<never> }).run(id, args);
    },
    ...extra,
  });
}

/** A row of the editor set, as its form does: an edit of the row's key. */
const set = (m: SnapshotsPanelModel, row: string, value: unknown) =>
  plugin.commands.transactions.edit(m.editorEdit(row)!, value);

async function reset() {
  await plugin.commands.run('snapshot.clear', { confirm: true });
  await plugin.commands.run('settings.set', { area: 'layout', values: { snapshots: {} } });
  runs.length = 0;
}

describe('the Snapshots tab model (viewer › Snapshots)', () => {
  it('a row: its number, its title, `#key` and the first line of its description as text', async () => {
    await reset();
    const m = model();
    await plugin.commands.run('snapshot.add', {
      title: 'The pocket',
      description: '# The pocket\n\nSee [the ligand](!focus-refs=lig) and **its** `contacts`.',
    });
    expect(m.rows.value).toEqual([
      { key: 'the-pocket', number: 1, title: 'The pocket', line: 'See the ligand and its contacts.', image: false },
    ]);
    expect(firstLine('| a | b |\n|---|---|\n- item\n[[Go]](#x) on')).toBe('Go on');
    m.dispose();
  });

  it('Add takes what it includes as a standing choice, kept per viewer; the new step is the current one', async () => {
    await reset();
    const m = model();
    expect(m.include.value).toEqual(plugin.config.snapshot.include);
    await m.setInclude(['camera', 'scene']);
    // in the levels' order, kept in the layout store (never in a session)
    expect(m.include.value).toEqual(['scene', 'camera']);
    expect(plugin.models.settings.group('layout').value.snapshots).toMatchObject({ include: ['scene', 'camera'] });
    await m.setInclude([]);
    expect(m.include.value).toEqual(['scene', 'camera']);
    const r = await m.add();
    expect(r.ok).toBe(true);
    const step = plugin.models.snapshots.steps.value[0];
    expect(step.include).toEqual(['scene', 'camera']);
    expect(m.current.value).toBe(step.key);
    expect(m.editor.value).toMatchObject({ key: step.key, showFor: plugin.config.snapshot.playDelayMs / 1000 });
    m.dispose();
  });

  it('Add names a step "Snapshot n" by the next number no row uses (after a remove too, the removed one kept for Restore)', async () => {
    await reset();
    const m = model();
    const titles = () => plugin.models.snapshots.steps.value.map((s) => s.title);
    await m.add();
    await m.add();
    expect(titles()).toEqual(['Snapshot 1', 'Snapshot 2']);
    await m.remove('snapshot-1');
    m.dismissRestore();
    await m.add();
    await m.add();
    expect(titles()).toEqual(['Snapshot 2', 'Snapshot 3', 'Snapshot 4']);
    expect(plugin.models.snapshots.steps.value.map((s) => s.key)).toEqual(['snapshot-2', 'snapshot-3', 'snapshot-4']);
    // a step named so elsewhere counts as used
    await plugin.commands.run('snapshot.add', { title: 'Snapshot 5' });
    await m.add();
    expect(titles().at(-1)).toBe('Snapshot 6');
    // the removed step while it can be restored keeps its name and key: Restore never makes one repeat
    await m.remove('snapshot-6');
    await m.add();
    await m.restore();
    expect(titles().slice(-2)).toEqual(['Snapshot 6', 'Snapshot 7']);
    const keys = plugin.models.snapshots.steps.value.map((s) => s.key);
    expect(new Set(keys).size).toBe(keys.length);
    await m.idle();
    m.dispose();
  });

  it('Add takes the view’s picture a moment later (the tile stands meanwhile); Retake takes it again; no view, no picture', async () => {
    await reset();
    let release: (png: string) => void = () => {};
    const png =
      'data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAAEAAAABCAYAAAAfFcSJAAAADUlEQVR42mP8z8BQDwAEhQGAhKmMIQAAAABJRU5ErkJggg==';
    const m = model({ thumbnail: () => new Promise((resolve) => (release = resolve)) });
    await m.add();
    // the step is there, its picture not yet
    expect(m.rows.value.map((r) => r.image)).toEqual([false]);
    release(png);
    await m.idle();
    expect(m.rows.value.map((r) => r.image)).toEqual([true]);
    expect(m.picture(m.rows.value[0].key)).toBeInstanceOf(Blob);
    // a retake drops the old picture (the engine's replace) and takes a new one
    const key = m.rows.value[0].key;
    await m.retake(key);
    expect(m.rows.value.map((r) => r.image)).toEqual([false]);
    release(png);
    await m.idle();
    expect(m.rows.value.map((r) => r.image)).toEqual([true]);
    m.dispose();
    // headless: no view, no picture, nothing run for it
    const none = model();
    await none.add();
    await none.idle();
    expect(none.rows.value.map((r) => r.image)).toEqual([true, false]);
    none.dispose();
  });

  it('a picture belongs to the step it was asked for: a re-added title never gets an old one; one taken after the view moved is dropped', async () => {
    await reset();
    const png =
      'data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAAEAAAABCAYAAAAfFcSJAAAADUlEQVR42mP8z8BQDwAEhQGAhKmMIQAAAABJRU5ErkJggg==';
    const held: ((png: string) => void)[] = [];
    const m = model({ thumbnail: () => new Promise((resolve) => held.push(resolve)) });
    await m.add();
    const old = m.rows.value[0].key;
    // the step goes and its title comes back (same key, another take) before the picture is there; let go first (a
    // newer removal: a restorable one keeps its key)
    await m.remove(old);
    await plugin.commands.run('snapshot.add', { title: 'Filler' });
    await plugin.commands.run('snapshot.remove', { key: 'filler' });
    await m.add();
    expect(m.rows.value.map((r) => r.key)).toEqual([old]);
    const second = m.idle();
    held[0](png);
    await new Promise((r) => setTimeout(r, 0));
    held[1]?.(png);
    await second;
    await m.idle();
    // the first picture was for a step that is gone: only the second take's lands, once
    expect(m.rows.value.map((r) => r.image)).toEqual([true]);
    expect(runs.filter((r) => r.id === 'snapshot.set-image')).toHaveLength(1);
    // the camera: a step with a camera whose view has moved gets no picture
    await reset();
    const moved = model({
      thumbnail: async () => png,
      run: async (id, args = {}) =>
        id === 'camera.snapshot'
          ? ({ ok: true, value: { position: [9, 9, 9], target: [0, 0, 0] } } as never)
          : (plugin.commands as unknown as { run(id: string, a: object): Promise<never> }).run(id, args),
    });
    const cam = vi
      .spyOn(plugin.models.snapshots, 'cameraOf')
      .mockReturnValue({ position: [1, 1, 1], target: [0, 0, 0] });
    await moved.add();
    await moved.idle();
    expect(moved.rows.value.map((r) => r.image)).toEqual([false]);
    cam.mockReturnValue({ position: [9, 9, 9], target: [0, 0, 0] });
    await moved.retake(moved.rows.value[0].key);
    await moved.idle();
    expect(moved.rows.value.map((r) => r.image)).toEqual([true]);
    cam.mockRestore();
    m.dispose();
    moved.dispose();
  });

  it('the list view is compact by default and kept in the layout store', async () => {
    await reset();
    const m = model();
    expect(m.listView.value).toBe('compact');
    await m.setListView('expanded');
    expect(m.listView.value).toBe('expanded');
    expect(model().listView.value).toBe('expanded');
    m.dispose();
  });

  it('a key is checked as typed (EC-181): empty, not a key or taken are said; a rename renames its links', async () => {
    await reset();
    const m = model();
    await plugin.commands.run('snapshot.add', { title: 'Overview' });
    await plugin.commands.run('snapshot.add', { title: 'Site', description: 'Back to [the start](#overview).' });
    await m.pick('overview');
    expect(m.keyProblem('')).toMatch(/cannot be empty/);
    expect(m.keyProblem('a b')).toMatch(/not a key/);
    expect(m.keyProblem('site')).toBe('The key "site" is taken by "Site": keys are unique');
    expect(m.keyProblem('overview')).toBeUndefined();
    // refused: nothing runs
    expect(await set(m, 'key', 'site')).toMatchObject({ ok: false, reason: m.keyProblem('site') });
    expect(runs.some((r) => r.id === 'snapshot.set-key')).toBe(false);
    await set(m, 'key', 'start');
    expect(plugin.models.snapshots.steps.value.map((s) => s.key)).toEqual(['start', 'site']);
    expect(plugin.models.snapshots.steps.value[1].description).toBe('Back to [the start](#start).');
    // the step keeps its pick under its new key, never unpicked between (no flicker, the focus kept)
    expect(m.picked.value).toBe('start');
    const seen: (string | undefined)[] = [];
    const sub = m.picked.subscribe((v) => seen.push(v));
    // renamed from elsewhere (the command menu, a host): the pick follows too
    await plugin.commands.run('snapshot.set-key', { key: 'start', to: 'intro' });
    expect(m.picked.value).toBe('intro');
    await set(m, 'key', 'first');
    expect(m.picked.value).toBe('first');
    expect(seen).not.toContain(undefined);
    sub.unsubscribe();
    m.dispose();
  });

  it('Remove is no undo step: Restore stays for restoreMs, then goes', async () => {
    await reset();
    const t = manualTimers();
    const m = model({ timers: t.timers, restoreMs: 8000 });
    await plugin.commands.run('snapshot.add', { title: 'One' });
    await plugin.commands.run('snapshot.add', { title: 'View 3' });
    const undoBefore = plugin.models.history.steps?.value?.length;
    await m.remove('view-3');
    expect(m.removed.value).toEqual({ key: 'view-3', title: 'View 3' });
    expect(plugin.models.history.steps?.value?.length).toBe(undoBefore);
    await m.restore();
    expect(m.removed.value).toBeUndefined();
    expect(plugin.models.snapshots.steps.value.map((s) => s.key)).toEqual(['one', 'view-3']);
    await m.remove('one');
    t.fire();
    expect(m.removed.value).toBeUndefined();
    m.dispose();
  });

  it('Restore’s ✕ ends it and its time; without it the time-out stays', async () => {
    await reset();
    const t = manualTimers();
    let cleared = 0;
    const m = model({
      timers: { setTimeout: t.timers.setTimeout, clearTimeout: () => (cleared++, t.timers.clearTimeout()) },
      restoreMs: 8000,
    });
    await plugin.commands.run('snapshot.add', { title: 'One' });
    await plugin.commands.run('snapshot.add', { title: 'Two' });
    await m.remove('two');
    m.dismissRestore();
    expect(m.removed.value).toBeUndefined();
    expect(cleared).toBe(1);
    expect(plugin.models.snapshots.steps.value.map((s) => s.key)).toEqual(['one']);
    await m.remove('one');
    expect(m.removed.value?.key).toBe('one');
    t.fire();
    expect(m.removed.value).toBeUndefined();
    m.dispose();
  });

  it('the row menu: Retake, Move up and down (greyed at the ends with why), Remove; Alt+arrows move by one', async () => {
    await reset();
    const m = model();
    for (const title of ['A', 'B', 'C']) await plugin.commands.run('snapshot.add', { title });
    const first = m.rowMenu('a');
    expect(first.map((i) => i.id)).toEqual(['retake', 'up', 'down', 'remove']);
    expect(first[1].reason).toBe('It is the first');
    expect(m.rowMenu('c')[2].reason).toBe('It is the last');
    await m.moveBy('c', -1);
    expect(plugin.models.snapshots.steps.value.map((s) => s.key)).toEqual(['a', 'c', 'b']);
    expect(await m.moveBy('a', -1)).toBeUndefined();
    m.dispose();
  });

  it('a click picks a step and shows it, a second unpicks it (the scene stays); the editor is the picked one', async () => {
    await reset();
    const m = model();
    await plugin.commands.run('snapshot.add', { title: 'A' });
    await plugin.commands.run('snapshot.add', { title: 'B' });
    expect(m.editor.value).toBeUndefined();
    await m.pick('a');
    expect(m.picked.value).toBe('a');
    expect(plugin.models.snapshots.current.value).toBe('a');
    expect(m.editor.value?.key).toBe('a');
    await m.pick('a');
    expect(m.picked.value).toBeUndefined();
    expect(m.editor.value).toBeUndefined();
    expect(plugin.models.snapshots.current.value).toBe('a');
    // removed, it is unpicked
    await m.pick('b');
    await m.remove('b');
    expect(m.picked.value).toBeUndefined();
    // the camera's ease: none headless (no camera kept), so no field and nothing runs
    await m.pick('a');
    expect(m.editor.value?.camera).toBeUndefined();
    m.dispose();
  });

  it("show for: seconds to the step's duration, the list's own value back to the list's (null)", async () => {
    await reset();
    const m = model();
    await plugin.commands.run('snapshot.add', { title: 'A' });
    await m.pick('a');
    await set(m, 'showFor', 3);
    expect(plugin.models.snapshots.steps.value[0].durationMs).toBe(3000);
    expect(m.editor.value?.showFor).toBe(3);
    await set(m, 'showFor', plugin.config.snapshot.playDelayMs / 1000);
    expect(runs.at(-1)).toEqual({ id: 'snapshot.set-duration', args: { key: 'a', ms: null } });
    expect(plugin.models.snapshots.steps.value[0].durationMs).toBeUndefined();
    m.dispose();
  });

  it("the camera's ease and its easing (v5's camera transition): each its own edit, the easing keeping the time; the editor shows them", async () => {
    await reset();
    const m = model();
    await plugin.commands.run('snapshot.add', { title: 'A' });
    await m.pick('a');
    // a step that keeps a camera, as a view captures it (v5's default: animate 250 ms, linear)
    const entry = (
      plugin.models.snapshots as unknown as { entry(k: string): { snapshot: Record<string, unknown> } }
    ).entry('a');
    entry.snapshot.camera = { current: {}, transitionStyle: 'animate', transitionDurationInMs: 250 };
    plugin.models.snapshots.sync();
    expect(m.editor.value).toMatchObject({ camera: 0.25, cameraEasing: 'linear' });
    await set(m, 'camera', 0.5);
    expect(runs.at(-1)).toEqual({ id: 'snapshot.set-camera-transition', args: { key: 'a', ms: 500 } });
    await set(m, 'cameraEasing', 'cubic-in-out');
    expect(runs.at(-1)).toEqual({
      id: 'snapshot.set-camera-transition',
      args: { key: 'a', ms: 500, easing: 'cubic-in-out' },
    });
    expect(m.editor.value).toMatchObject({ camera: 0.5, cameraEasing: 'cubic-in-out' });
    m.dispose();
  });
});
