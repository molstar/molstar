/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { PluginCommands } from '@molstar/engine/commands';
import { checkConformance } from '../../../commands/conformance.js';
import type { ManualClock } from '../../../engine/ports.js';
import { clearScene, load1cbs, type SceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import type { SavedFile } from '../../../session/index.js';
import { sessionCodecs } from '../../../session/io.js';
import { stepKeys } from '../../../session/meta.js';
import { translateV5 } from '../../../session/v5.js';
import { sessionFeatures, sessionTestPlugin, treeOf } from '../../../session/_test/fixture.js';
import { Keys } from '../../keys/index.js';
import { setTransientCells } from '../../../engine/transient-cells.js';
import { transientFilter } from '../../../engine/transient-filter.js';
import { StructureComponent } from '@molstar/engine/state/transforms/structure/selection';
import { MolScriptBuilder as MS } from '@molstar/struct-query-language/language/builder';
import { CreateGroup } from '@molstar/engine/state/transforms/misc/group';
import { standInCanvasHost } from '../../canvas/_test/stand-in.js';

// The story (plugin › Session › Snapshots): its list edits are saved, not undone; applying and playing are viewing,
// on the clock port; the story's keys through the keymap (the keys feature composed).
let p: SceneTestPlugin;
let clock: ManualClock;
let one: Awaited<ReturnType<typeof load1cbs>>;
beforeAll(async () => {
  p = await sessionTestPlugin({ features: [...sessionFeatures(), Keys] });
  clock = p.plugin.host.clock as ManualClock;
});
afterAll(() => p.dispose());
beforeEach(async () => {
  await p.run('snapshot.stop');
  await p.run('session.clear', { confirm: true });
  await clearScene(p.engine);
  one = await load1cbs(p.engine);
});

const OnePixel = 'iVBORw0KGgoAAAANSUhEUgAAAAEAAAABCAYAAAAfFcSJAAAADUlEQVR42mP8z8BQDwAEhQGAhKmMIQAAAABJRU5ErkJggg==';
const keys = () => p.models.snapshots.steps.value.map((s) => s.key);
const hidden = () => !!p.engine.state.data.cells.get(one.cartoon)?.state.isHidden;

describe('the story', () => {
  it('add keys a step from its title, includes data, scene and camera, and is no undo step', async () => {
    const steps = p.models.history.steps.value.length;
    const r = await p.run<{ key: string }>('snapshot.add', { title: 'Binding site' });
    expect(r.data).toEqual({ key: 'binding-site' });
    await p.run('snapshot.add', { title: 'Binding site' });
    expect(keys()).toEqual(['binding-site', 'binding-site-2']);
    expect(p.models.snapshots.steps.value[0]).toMatchObject({
      title: 'Binding site',
      include: ['data', 'scene', 'camera'],
    });
    expect(p.models.history.steps.value.length).toBe(steps);
  });

  it('a step takes a picture (v5’s image): with Add or set after it; Retake drops it, an empty one removes it', async () => {
    const png = `data:image/png;base64,${OnePixel}`;
    await p.run('snapshot.add', { title: 'With picture', image: png });
    await p.run('snapshot.add', { title: 'Later' });
    expect(p.models.snapshots.steps.value.map((s) => s.image)).toEqual([true, false]);
    expect(p.models.snapshots.image('with-picture')).toBeInstanceOf(Blob);
    await p.run('snapshot.set-image', { key: 'later', image: png });
    expect(p.models.snapshots.steps.value.map((s) => s.image)).toEqual([true, true]);
    expect((await (p.models.snapshots.image('later') as Blob).arrayBuffer()).byteLength).toBeGreaterThan(20);
    // the engine's replace drops the old picture: the view captures the new one
    await p.run('snapshot.retake', { key: 'later' });
    expect(p.models.snapshots.steps.value[1].image).toBe(false);
    await p.run('snapshot.set-image', { key: 'with-picture', image: '' });
    expect(p.models.snapshots.steps.value[0].image).toBe(false);
    // base64 that does not decode: refused by `add` before its step is made
    const n = keys().length;
    await expect(p.run('snapshot.add', { title: 'broken', image: 'data:image/png;base64,@@@' })).rejects.toMatchObject({
      code: 'struct.session.bad-thumbnail',
    });
    expect(keys()).toHaveLength(n);
    // not a PNG data URL: refused with the thumbnail's code
    await expect(
      p.run('snapshot.set-image', { key: 'later', image: 'data:image/jpeg;base64,AAAA' }),
    ).rejects.toMatchObject({
      code: 'struct.session.bad-thumbnail',
    });
  });

  it('an undo after a snapshot was applied restores the scene only: the current step and the list are untouched (EC-135)', async () => {
    await p.run('snapshot.add', { title: 'shown' });
    await p.run('scene.set-visibility', { node: one.cartoon, visible: false });
    await p.run('snapshot.add', { title: 'hidden' });
    await p.run('snapshot.apply', { key: 'shown' });
    expect(p.models.snapshots.current.value).toBe('shown');
    // an edit after the apply is the undo step: the apply is viewing
    await p.run('scene.set-visibility', { node: one.cartoon, visible: true });
    await p.run('scene.set-visibility', { node: one.cartoon, visible: false });
    expect(hidden()).toBe(true);
    const before = p.models.snapshots.steps.value;
    await p.run('history.undo');
    expect(hidden()).toBe(false);
    expect(p.models.snapshots.current.value).toBe('shown');
    expect(p.models.snapshots.steps.value).toEqual(before);
    expect(keys()).toEqual(['shown', 'hidden']);
  });

  it('apply shows a step: viewing (no undo step), the step current', async () => {
    await p.run('snapshot.add', { title: 'shown' });
    await p.run('scene.set-visibility', { node: one.cartoon, visible: false });
    await p.run('snapshot.add', { title: 'hidden' });
    const steps = p.models.history.steps.value.length;
    await p.run('snapshot.apply', { key: 'shown' });
    expect(hidden()).toBe(false);
    expect(p.models.snapshots.current.value).toBe('shown');
    await p.run('snapshot.next');
    expect(hidden()).toBe(true);
    await p.run('snapshot.previous');
    expect(hidden()).toBe(false);
    expect(p.models.history.steps.value.length).toBe(steps);
    await expect(p.run('snapshot.apply', { key: 'nope' })).rejects.toMatchObject({ code: 'struct.snapshot.not-found' });
  });

  it('steps loaded under one key are each reached: the first keeps it, a later one gets `-2`', () => {
    // one key for all: each number tried once, not from the start again for each
    let reads = 0;
    const has = Set.prototype.has;
    const spy = vi.spyOn(Set.prototype, 'has').mockImplementation(function (this: Set<unknown>, v) {
      reads++;
      return has.call(this, v);
    });
    const many = stepKeys(Array.from({ length: 500 }, () => ({ key: 'a' })));
    spy.mockRestore();
    expect(many.at(-1)).toBe('a-500');
    expect(reads).toBeLessThan(500 * 6);
    expect(stepKeys([{ key: 'a' }, { key: 'a' }, { key: 'a-2' }, {}, { key: 'a' }])).toEqual([
      'a',
      'a-3',
      'a-2',
      'step-1',
      'a-4',
    ]);
  });

  it('remove, then restore within config.snapshot.restoreMs puts it back where it was', async () => {
    for (const t of ['a', 'b', 'c']) await p.run('snapshot.add', { title: t });
    await p.run('snapshot.remove', { key: 'b' });
    expect(keys()).toEqual(['a', 'c']);
    expect(p.models.snapshots.lastRemoved.value?.key).toBe('b');
    await p.run('snapshot.restore-removed');
    expect(keys()).toEqual(['a', 'b', 'c']);
    await expect(p.run('snapshot.restore-removed')).rejects.toMatchObject({ code: 'struct.snapshot.nothing-removed' });
  });

  it('a new key skips the restorable removed step’s: its restore never repeats a key', async () => {
    for (const t of ['a', 'b', 'c']) await p.run('snapshot.add', { title: t });
    await p.run('snapshot.remove', { key: 'c' });
    expect((await p.run<{ key: string }>('snapshot.add', { title: 'c' })).data).toEqual({ key: 'c-2' });
    await p.run('snapshot.restore-removed');
    expect(keys()).toEqual(['a', 'b', 'c', 'c-2']);
  });

  it('a removed step’s picture is deleted once it can no longer be restored: a newer removal, its time passed, a clear (dispose: the engine’s asset manager goes with it)', async () => {
    const png = `data:image/png;base64,${OnePixel}`;
    const assets = p.engine.managers.asset;
    const pictures = () =>
      assets.assets.filter((a) => a.asset.kind === 'file' && /-image\.png$/.test(a.asset.name)).length;
    const before = pictures();
    for (const t of ['a', 'b', 'c', 'd']) await p.run('snapshot.add', { title: t, image: png });
    expect(pictures()).toBe(before + 4);
    // removed: kept for its restore
    await p.run('snapshot.remove', { key: 'a' });
    expect(pictures()).toBe(before + 4);
    // a newer removal: the one before can no longer be restored, its picture goes
    await p.run('snapshot.remove', { key: 'b' });
    expect(pictures()).toBe(before + 3);
    await p.run('snapshot.restore-removed');
    expect(pictures()).toBe(before + 3);
    // past config.snapshot.restoreMs: let go at the list's next change
    await p.run('snapshot.remove', { key: 'b' });
    const now = performance.now();
    vi.spyOn(performance, 'now').mockReturnValue(now + p.plugin.config.snapshot.restoreMs + 1);
    try {
      expect((await p.run('snapshot.restore-removed')).changed).toBe(false);
      expect(pictures()).toBe(before + 2);
      expect(p.models.snapshots.lastRemoved.value).toBeUndefined();
    } finally {
      vi.restoreAllMocks();
    }
    // a clear: the removed one's too
    await p.run('snapshot.remove', { key: 'c' });
    await p.run('snapshot.clear', { confirm: true });
    expect(pictures()).toBe(before);
  });

  it('move, rename, describe, set a duration; a key renamed with its links in every description', async () => {
    await p.run('snapshot.add', { title: 'a', description: 'Go to [b](#b) or [b again](!apply-snapshot=b)' });
    await p.run('snapshot.add', { title: 'b' });
    await p.run('snapshot.move', { key: 'b', to: 0 });
    expect(keys()).toEqual(['b', 'a']);
    expect((await p.run('snapshot.move', { key: 'b', to: 0 })).changed).toBe(false);
    await p.run('snapshot.rename', { key: 'a', title: 'First' });
    await p.run('snapshot.set-key', { key: 'b', to: 'site' });
    expect(keys()).toEqual(['site', 'a']);
    expect(p.models.snapshots.steps.value[1]).toMatchObject({
      title: 'First',
      description: 'Go to [b](#site) or [b again](!apply-snapshot=site)',
    });
    await expect(p.run('snapshot.set-key', { key: 'site', to: 'a' })).rejects.toMatchObject({
      code: 'struct.snapshot.key-taken',
    });
    await expect(p.run('snapshot.set-key', { key: 'site', to: 'a b' })).rejects.toMatchObject({
      code: 'struct.snapshot.invalid-key',
    });
    await p.run('snapshot.set-description', { key: 'site', description: 'The site' });
    await p.run('snapshot.set-duration', { key: 'site', ms: 400 });
    expect(p.models.snapshots.steps.value[0]).toMatchObject({ description: 'The site', durationMs: 400 });
    await expect(p.run('snapshot.set-duration', { ms: -1 })).rejects.toMatchObject({
      code: 'struct.snapshot.invalid-duration',
    });
  });

  it("the camera's ease into a step (v5's camera transition): animate for a duration, 0 jumps; a step without a camera has none", async () => {
    await p.run('snapshot.add', { title: 'eased' });
    // headless, a step keeps no camera: nothing to ease
    expect(p.models.snapshots.steps.value[0].cameraMs).toBeUndefined();
    const r = await p.run('snapshot.set-camera-transition', { key: 'eased', ms: 800 });
    expect(r).toMatchObject({ changed: false });
    // a step with a camera (as a view captures it, v5's default: animate 250 ms)
    const entry = (p.models.snapshots as unknown as { entry(k: string): { snapshot: Record<string, unknown> } }).entry(
      'eased',
    );
    entry.snapshot.camera = { current: {}, transitionStyle: 'animate', transitionDurationInMs: 250 };
    p.models.snapshots.sync();
    expect(p.models.snapshots.steps.value[0].cameraMs).toBe(250);
    await p.run('snapshot.set-camera-transition', { key: 'eased', ms: 800 });
    expect(p.models.snapshots.steps.value[0].cameraMs).toBe(800);
    expect(entry.snapshot.camera).toMatchObject({ transitionStyle: 'animate', transitionDurationInMs: 800 });
    // 0 jumps: `animate` over 0 ms (the engine's `instant` passes no duration, and its camera reset eases 250 ms)
    await p.run('snapshot.set-camera-transition', { key: 'eased', ms: 0 });
    expect(p.models.snapshots.steps.value[0].cameraMs).toBe(0);
    expect(entry.snapshot.camera).toMatchObject({ transitionStyle: 'animate', transitionDurationInMs: 0 });
    // an older session's step with no duration shows the engine's default
    entry.snapshot.camera = { current: {}, transitionStyle: 'instant' };
    p.models.snapshots.sync();
    expect(p.models.snapshots.steps.value[0].cameraMs).toBe(250);
    await expect(p.run('snapshot.set-camera-transition', { key: 'eased', ms: -1 })).rejects.toThrow(/ms/);
  });

  it("the camera's easing into a step (v5's, linear by default): kept with its duration, applied by the engine", async () => {
    const standIn = standInCanvasHost();
    await p.plugin.attachCanvas(standIn.host);
    try {
      await p.run('snapshot.add', { title: 'eased' });
      expect(p.models.snapshots.steps.value[0]).toMatchObject({ cameraMs: 250, cameraEasing: 'linear' });
      await p.run('snapshot.set-camera-transition', { key: 'eased', ms: 600, easing: 'cubic-in-out' });
      expect(p.models.snapshots.steps.value[0]).toMatchObject({ cameraMs: 600, cameraEasing: 'cubic-in-out' });
      // a duration alone keeps the easing
      await p.run('snapshot.set-camera-transition', { key: 'eased', ms: 500 });
      expect(p.models.snapshots.steps.value[0]).toMatchObject({ cameraMs: 500, cameraEasing: 'cubic-in-out' });
      await p.run('snapshot.apply', { key: 'eased' });
      expect(standIn.moves.at(-1)).toMatchObject({ durationMs: 500, easing: 'cubic-in-out' });
      await expect(
        p.run('snapshot.set-camera-transition', { key: 'eased', ms: 500, easing: 'bouncy' }),
      ).rejects.toThrow(/easing/);
    } finally {
      p.plugin.detachCanvas();
      // the frames the canvas asked for run now, not in a later test's count of pending ones
      clock.step(0);
    }
  });

  it('a camera written with no view is kept and applied when a view attaches; a step’s camera applied with none is skipped silently (EC-257)', async () => {
    await p.run('camera.set', { camera: { position: [0, 0, 77], target: [0, 0, 0] } });
    await p.run('snapshot.add', { title: 'cam' });
    const entries = p.models.log.entries.value.length;
    // no view attached: the step shows its data, its camera has nowhere to go and says nothing
    await p.run('snapshot.apply', { key: 'cam' });
    expect(p.models.log.entries.value.length).toBe(entries);
    // the camera set meanwhile is pending; the view that attaches takes it
    await p.run('camera.set', { camera: { position: [0, 0, 91], target: [0, 0, 0] } });
    const standIn = standInCanvasHost();
    await p.plugin.attachCanvas(standIn.host);
    try {
      expect([...standIn.canvas3d.camera.getSnapshot().position]).toEqual([0, 0, 91]);
      expect(p.models.log.entries.value.length).toBe(entries);
    } finally {
      p.plugin.detachCanvas();
      // the frames the canvas asked for run now, not in a later test's count of pending ones
      clock.step(0);
    }
  });

  it('play steps on the clock: each step shows for its duration, then the next; stop ends it', async () => {
    await p.run('snapshot.add', { title: 'shown' });
    await p.run('scene.set-visibility', { node: one.cartoon, visible: false });
    await p.run('snapshot.add', { title: 'hidden' });
    await p.run('snapshot.set-duration', { key: 'shown', ms: 100 });
    await p.run('snapshot.play', { restart: true });
    expect(p.models.snapshots.playing.value).toBe(true);
    expect(p.models.snapshots.current.value).toBe('shown');
    clock.step(16);
    clock.step(50);
    await p.settle();
    expect(p.models.snapshots.current.value).toBe('shown');
    clock.step(60);
    await p.settle();
    expect(p.models.snapshots.current.value).toBe('hidden');
    expect(hidden()).toBe(true);
    await p.run('snapshot.stop');
    expect(p.models.snapshots.playing.value).toBe(false);
    expect(clock.pendingFrames).toBe(0);
  });

  it('a frame while the next step is still being shown waits for it: steps never shown two at once', async () => {
    for (const t of ['a', 'b', 'c']) {
      await p.run('snapshot.add', { title: t });
      await p.run('snapshot.set-duration', { key: t, ms: 10 });
    }
    await p.run('snapshot.play', { restart: true });
    expect(p.models.snapshots.current.value).toBe('a');
    // the first frame starts a's time; at the second it has passed: b is being shown; the third comes before it is
    clock.step(16);
    clock.step(16);
    clock.step(16);
    await p.settle();
    expect(p.models.snapshots.current.value).toBe('b');
    await p.run('snapshot.stop');
  });

  it('a transition plays its frames on the clock and ends', async () => {
    await p.run('snapshot.add', { title: 't' });
    const data = p.engine.state.data.getSnapshot();
    await p.run('snapshot.set-transition', {
      key: 't',
      transition: {
        frames: [
          { durationInMs: 50, data },
          { durationInMs: 50, data },
        ],
      },
    });
    expect(p.models.snapshots.steps.value[0].transition).toBe(true);
    expect((await p.run('snapshot.play-transition', { key: 't' })).changed).not.toBe(false);
    expect(p.models.snapshots.transitionPlaying.value).toBe(true);
    clock.step(16);
    clock.step(200);
    await p.settle();
    expect(p.models.snapshots.transitionPlaying.value).toBe(false);
  });

  const withTransition = async (key: string, o: { loop?: boolean; autoplay?: boolean } = {}) => {
    await p.run('snapshot.add', { title: key });
    const data = p.engine.state.data.getSnapshot();
    await p.run('snapshot.set-transition', {
      key,
      transition: {
        ...o,
        frames: [
          { durationInMs: 50, data },
          { durationInMs: 50, data },
        ],
      },
    });
  };

  it("the current step's transition is read: its length, loop and time (0 without one)", async () => {
    await p.run('snapshot.add', { title: 'plain' });
    await withTransition('t', { loop: true });
    const s = p.models.snapshots;
    await p.run('snapshot.apply', { key: 'plain' });
    expect([s.transitionDuration.value, s.transitionTime.value, s.transitionLoop.value]).toEqual([0, 0, false]);
    await p.run('snapshot.apply', { key: 't' });
    expect([s.transitionDuration.value, s.transitionLoop.value]).toEqual([100, true]);
  });

  it('seek shows a time held to the length and stops what plays (a scrub took over)', async () => {
    await withTransition('t');
    const s = p.models.snapshots;
    await p.run('snapshot.play-transition', { key: 't' });
    expect(s.transitionPlaying.value).toBe(true);
    await p.run('snapshot.seek', { time: 60 });
    expect(s.transitionPlaying.value).toBe(false);
    expect(s.transitionTime.value).toBe(60);
    await p.run('snapshot.seek', { time: 5000 });
    expect(s.transitionTime.value).toBe(100);
    expect(clock.pendingFrames).toBe(0);
  });

  it("the frames of a step that wait are not shown over the next step: each one's nodes are made once", async () => {
    await p.run('snapshot.add', { title: 'next' });
    const b = p.engine.state.data.build();
    const group = b.toRoot().apply(CreateGroup, { label: 'the last step only' }).ref;
    await b.commit();
    await withTransition('t');
    const { data } = p.engine.state;
    // one frame under way, one waiting, as a transition that plays has them
    p.engine.managers.snapshot.setSnapshotAnimationFrame(10, true);
    p.engine.managers.snapshot.setSnapshotAnimationFrame(60, true);
    const made: string[] = [];
    const sub = data.events.cell.created.subscribe((e) => made.push(e.ref));
    await p.run('snapshot.apply', { key: 'next' });
    await p.plugin.settle();
    sub.unsubscribe();
    expect(data.cells.has(group)).toBe(false);
    expect(made).toEqual([]);
  });

  it('scrubbing a transition applies each frame without log entries, and the plugin settles when the scrub stops (EC-184)', async () => {
    await withTransition('t');
    const s = p.models.snapshots;
    await p.run('snapshot.apply', { key: 't' });
    const entries = p.models.log.entries.value.length;
    for (const time of [10, 40, 90, 60]) {
      await p.run('snapshot.seek', { time });
      expect(s.transitionTime.value).toBe(time);
    }
    // frames only: nothing said per frame; once the scrub stops the plugin has no work left
    expect(p.models.log.entries.value.length).toBe(entries);
    expect((await p.plugin.settle()).settled).toBe(true);
    expect(clock.pendingFrames).toBe(0);
  });

  it('a transition whose frames ask too much in a second stands still, and says so', async () => {
    const heavy = (frame: number) => {
      const asked = Array.from({ length: 1000 }, (_, i) => MS.core.rel.neq([MS.ammp('id'), 1e7 + frame * 1000 + i]));
      return MS.struct.generator.atomGroups({ 'atom-test': MS.core.logic.and(asked) });
    };
    const { ref } = await p.engine
      .build()
      .to(one.structure)
      .apply(StructureComponent, { type: { name: 'expression', params: heavy(0) }, nullIfEmpty: true, label: 'Heavy' })
      .commit();
    await p.run('snapshot.add', { title: 'heavy' });
    const data = p.engine.state.data.getSnapshot();
    const frames = Array.from({ length: 30 }, (_, i) => {
      const next = structuredClone(data);
      const at = next.tree.transforms.find((t) => t.ref === ref)! as { params: any; version: string };
      at.params = { ...at.params, type: { name: 'expression', params: heavy(i + 1) } };
      at.version = `frame-${i}`;
      return { durationInMs: 20, data: next };
    });
    await p.run('snapshot.set-transition', { key: 'heavy', transition: { frames } });
    await p.run('snapshot.play-transition', { key: 'heavy' });
    const s = p.models.snapshots;
    for (let i = 0; i < 30 && s.transitionPlaying.value; i++) {
      clock.step(20);
      await p.settle();
    }
    expect(s.transitionPlaying.value).toBe(false);
    expect(s.transitionTime.value).toBeLessThan(500);
    const said = p.plugin.issues.value.filter((i) => i.code === 'struct.snapshot.too-heavy');
    expect(said.map((i) => i.message)).toEqual([expect.stringMatching(/^The animation of "heavy" stands still/)]);
    // the scene is as that frame has it, and the next change is made
    expect(p.engine.state.data.cells.get(ref)?.status).toBe('ok');
  });

  it('a transition plays from a time; from its end (no loop) it replays from the start', async () => {
    await withTransition('t');
    const s = p.models.snapshots;
    await p.run('snapshot.apply', { key: 't' });
    await p.run('snapshot.play-transition', { from: 40 });
    clock.step(16);
    clock.step(30);
    expect(s.transitionTime.value).toBe(70);
    clock.step(100);
    expect(s.transitionPlaying.value).toBe(false);
    expect(s.transitionTime.value).toBe(100);
    await p.run('snapshot.play-transition', { from: 100 });
    clock.step(16);
    expect(s.transitionTime.value).toBe(0);
    await p.run('snapshot.stop');
  });

  it('an autoplaying transition plays on the clock when its step shows, and keeps the story playing', async () => {
    await p.run('snapshot.add', { title: 'a' });
    await withTransition('t', { autoplay: true });
    const s = p.models.snapshots;
    await p.run('snapshot.apply', { key: 'a' });
    await p.run('snapshot.play', { delayMs: 10 });
    clock.step(16);
    clock.step(20);
    await p.settle();
    expect(s.current.value).toBe('t');
    expect(s.transitionPlaying.value).toBe(true);
    expect(s.playing.value).toBe(true);
    await p.run('snapshot.stop');
    expect([s.playing.value, s.transitionPlaying.value]).toEqual([false, false]);
    expect(clock.pendingFrames).toBe(0);
  });

  it("a transition the engine started (a snapshot it applied, as a document's load does) is the model's", async () => {
    await p.run('snapshot.add', { title: 'a' });
    await withTransition('t', { autoplay: true });
    const s = p.models.snapshots;
    const id = p.engine.managers.snapshot.state.entries.find((e) => e.key === 't')!.snapshot.id;
    await PluginCommands.State.Snapshots.Apply(p.engine, { id });
    await new Promise((r) => setTimeout(r, 0));
    await p.settle();
    expect(s.current.value).toBe('t');
    expect(p.engine.managers.animation.isAnimating).toBe(false);
    expect(s.transitionPlaying.value).toBe(true);
    clock.step(16);
    clock.step(40);
    expect(s.transitionTime.value).toBe(40);
    await p.run('snapshot.stop');
    expect(s.transitionPlaying.value).toBe(false);
    expect(clock.pendingFrames).toBe(0);
  });

  it('autoplay off (reduced motion): a step shows its transition at the start, waiting for its play', async () => {
    await p.run('snapshot.add', { title: 'a' });
    await withTransition('t', { autoplay: true });
    const s = p.models.snapshots;
    s.setAutoplay(false);
    try {
      await p.run('snapshot.apply', { key: 't' });
      expect(s.transitionPlaying.value).toBe(false);
      const id = p.engine.managers.snapshot.state.entries.find((e) => e.key === 't')!.snapshot.id;
      await PluginCommands.State.Snapshots.Apply(p.engine, { id });
      await new Promise((r) => setTimeout(r, 0));
      expect(p.engine.managers.animation.isAnimating).toBe(false);
      expect(s.transitionPlaying.value).toBe(false);
      await p.run('snapshot.play-transition');
      expect(s.transitionPlaying.value).toBe(true);
    } finally {
      s.setAutoplay(true);
      await p.run('snapshot.stop');
    }
  });

  it("the current transition's shortest frame is read (a scrubber's step)", async () => {
    await withTransition('t');
    await p.run('snapshot.apply', { key: 't' });
    expect(p.models.snapshots.transitionFrameMs.value).toBe(50);
  });

  it('the story keys: Space plays or pauses, `,` `.` a frame on the canvas, ← → a step anywhere; a key with nothing to do goes on', async () => {
    const none = { shift: false, alt: false, control: false, meta: false };
    const press = async (key: string, scope = 'canvas') => {
      const command = p.plugin.input.keyInput(key, none, scope);
      await p.settle();
      return command;
    };
    const s = p.models.snapshots;
    await p.run('snapshot.add', { title: 'plain' });
    // one step without an animation: Space has nothing to play and goes on as a key event
    expect(await press(' ')).toBeUndefined();
    await withTransition('t');
    await p.run('snapshot.apply', { key: 't' });
    expect(await press(' ')).toBe('snapshot.toggle-play');
    expect(s.playing.value).toBe(true);
    expect(await press(' ')).toBe('snapshot.toggle-play');
    expect(s.playing.value).toBe(false);
    expect(await press('.')).toBe('snapshot.frame-forward');
    expect(s.transitionTime.value).toBe(50);
    expect(await press('.')).toBe('snapshot.frame-forward');
    expect(s.transitionTime.value).toBe(100);
    expect(await press(',')).toBe('snapshot.frame-back');
    expect(s.transitionTime.value).toBe(50);
    expect(await press('arrowleft')).toBe('snapshot.previous');
    expect(s.current.value).toBe('plain');
    // the animation's keys: a step without one refuses them; in a panel they are the panel's
    expect(p.plugin.commands.describe('snapshot.frame-forward')?.available).toBe(false);
    expect(await press(' ', 'panel:scene')).toBeUndefined();
    expect(await press('arrowright', 'panel:scene')).toBe('snapshot.next');
    expect(await press('arrowleft', 'global')).toBe('snapshot.previous');
    // a one-step story with an animation: Space plays the animation
    await p.run('snapshot.remove', { key: 'plain' });
    await p.run('snapshot.seek', { key: 't', time: 0 });
    expect(await press(' ')).toBe('snapshot.toggle-play');
    expect([s.playing.value, s.transitionPlaying.value]).toEqual([false, true]);
    await p.run('snapshot.stop');
  });

  it("the story keys are the keymap's: listed with their command, remapped by the keys behavior's table", async () => {
    const binding = (id: string) => p.models.keys.keymap.value.bindings.find((b) => b.command === id);
    expect(binding('snapshot.toggle-play')).toMatchObject({ keys: [' '], scope: 'canvas', layer: 'command' });
    expect(binding('snapshot.previous')).toMatchObject({ keys: ['arrowleft'], scope: 'global' });
    await p.plugin.behaviors.update('core.behavior.keys', { table: { 'snapshot.toggle-play': 'k' } });
    try {
      expect(binding('snapshot.toggle-play')).toMatchObject({ keys: ['k'], layer: 'table' });
    } finally {
      // `undefined` removes the entry: the command's own key again, for the tests after this one
      await p.plugin.behaviors.update('core.behavior.keys', { table: { 'snapshot.toggle-play': undefined } });
    }
    expect(binding('snapshot.toggle-play')).toMatchObject({ keys: [' '], layer: 'command' });
  });

  it('clear asks first; a command needing a step is blocked without one', async () => {
    await expect(p.run('snapshot.next')).rejects.toMatchObject({ code: 'struct.snapshot.none' });
    await p.run('snapshot.add', { title: 'a' });
    await expect(p.run('snapshot.clear')).rejects.toMatchObject({ code: 'struct.snapshot.confirm-required' });
    await p.run('snapshot.clear', { confirm: true });
    expect(keys()).toEqual([]);
  });

  it('steps are saved as patches over the data level and open again, the current step with them', async () => {
    await p.run('snapshot.add', { title: 'shown' });
    await p.run('scene.set-visibility', { node: one.cartoon, visible: false });
    await p.run('snapshot.add', { title: 'hidden', include: ['data'] });
    await p.run('scene.set-visibility', { node: one.cartoon, visible: true });
    const file = (await p.run<SavedFile>('session.save')).data!;
    const text = sessionCodecs.sexpr.print(await treeOf(file.bytes));
    expect(text).toContain('(step hidden');
    expect(text).toContain(':form patch');
    await p.run('session.clear', { confirm: true });
    expect(keys()).toEqual([]);
    await p.run('session.open', { file: { name: file.name, bytes: file.bytes } });
    expect(keys()).toEqual(['shown', 'hidden']);
    expect(p.models.snapshots.steps.value[1].include).toEqual(['data']);
    expect(p.models.snapshots.current.value).toBe('hidden');
    await p.run('snapshot.apply', { key: 'hidden' });
    expect(hidden()).toBe(true);
  });

  it('a step’s transition is edited (v5’s frames): a frame from the scene, its length, autoplay, loop, a frame removed', async () => {
    await p.run('snapshot.add', { title: 'moves' });
    const step = () => p.models.snapshots.steps.value[0];
    expect(step().transition).toBe(false);
    await expect(p.run('snapshot.edit-transition', { key: 'moves', loop: true })).rejects.toMatchObject({
      code: 'struct.snapshot.no-transition',
    });
    await p.run('snapshot.add-frame', { key: 'moves', durationMs: 400 });
    await p.run('scene.set-visibility', { node: one.cartoon, visible: false });
    await p.run('snapshot.add-frame', { key: 'moves' });
    expect(step()).toMatchObject({ transition: true, frames: [400, 1000], autoplay: false, loop: false });
    expect(p.models.snapshots.transitionDuration.value).toBe(1400);
    await p.run('snapshot.edit-transition', { key: 'moves', durations: [500, 700], autoplay: true, loop: true });
    expect(step()).toMatchObject({ frames: [500, 700], autoplay: true, loop: true });
    expect((await p.run('snapshot.edit-transition', { key: 'moves', durations: [500, 700], loop: true })).changed).toBe(
      false,
    );
    await expect(p.run('snapshot.edit-transition', { key: 'moves', durations: [1] })).rejects.toMatchObject({
      code: 'struct.snapshot.bad-frames',
    });
    await expect(p.run('snapshot.edit-transition', { key: 'moves', remove: 5 })).rejects.toMatchObject({
      code: 'struct.snapshot.bad-frames',
    });
    await p.run('snapshot.edit-transition', { key: 'moves', remove: 0 });
    expect(step().frames).toEqual([700]);
    await p.run('snapshot.edit-transition', { key: 'moves', remove: 0 });
    expect(step().transition).toBe(false);
    await p.run('scene.set-visibility', { node: one.cartoon, visible: true });
  });

  it('a transition’s frames are bounded and clean: lengths 1 to 600,000 ms, at most 100 frames, no transient cells in a frame', async () => {
    await p.run('snapshot.add', { title: 'bounded' });
    await p.run('snapshot.add-frame', { key: 'bounded' });
    for (const d of [[0], [600_001], [Number.NaN]])
      await expect(p.run('snapshot.edit-transition', { key: 'bounded', durations: d })).rejects.toMatchObject({
        code: 'struct.snapshot.bad-frames',
      });
    // a drawing in the tree is not stored in the frame
    const engine = p.plugin.host.engine;
    await engine
      .build()
      .to(one.cartoon)
      .apply(CreateGroup, { label: 'drawing' }, { tags: ['drawing-test'] })
      .commit();
    setTransientCells(engine.state.data, transientFilter(['drawing-test']), 'test');
    const stored = () =>
      JSON.stringify(
        engine.managers.snapshot.getEntry(engine.managers.snapshot.state.current)!.snapshot.transition!.frames.at(-1)!
          .data,
      );
    await p.run('snapshot.add-frame', { key: 'bounded' });
    setTransientCells(engine.state.data, undefined, 'test');
    expect(stored()).not.toContain('"drawing"');
    for (let i = 2; i < 100; i++) await p.run('snapshot.add-frame', { key: 'bounded' });
    expect(p.models.snapshots.steps.value.find((x) => x.key === 'bounded')!.frames).toHaveLength(100);
    await expect(p.run('snapshot.add-frame', { key: 'bounded' })).rejects.toMatchObject({
      code: 'struct.snapshot.bad-frames',
    });
  });

  it('play on load (v5’s option): a session saved with it plays its story when opened, one without it does not; v5’s `playback.isPlaying` too', async () => {
    await p.run('snapshot.add', { title: 'one' });
    await p.run('snapshot.add', { title: 'two' });
    const plain = (await p.run<SavedFile>('session.save')).data!;
    const loud = (await p.run<SavedFile>('session.save', { playOnLoad: true })).data!;
    expect(sessionCodecs.sexpr.print(await treeOf(loud.bytes))).toContain(':play-on-load true');
    expect(sessionCodecs.sexpr.print(await treeOf(plain.bytes))).not.toContain('play-on-load');
    for (const [file, plays] of [
      [plain, false],
      [loud, true],
    ] as const) {
      await p.run('session.clear', { confirm: true });
      await p.run('session.open', { file: { name: file.name, bytes: file.bytes } });
      await p.settle();
      expect(p.models.snapshots.playing.value).toBe(plays);
      await p.run('snapshot.stop');
    }
    // a session dropped or read from an address is opened by `session.open` in the load's step: it plays too
    await p.run('session.clear', { confirm: true });
    await p.run('data.load-files', { files: [{ name: loud.name, bytes: loud.bytes }] });
    await p.settle();
    expect(p.models.snapshots.playing.value).toBe(true);
    await p.run('snapshot.stop');
    // v5's state with `playback.isPlaying` (what its upload's "play on load" wrote) is translated to the same flag
    const entry = (n: number) => ({
      timestamp: n,
      snapshot: p.engine.state.getSnapshot({ camera: false, canvas3d: false }),
    });
    const v5 = translateV5({
      entries: [entry(0), entry(1)],
      playback: { isPlaying: true, nextSnapshotDelayInMs: 1500 },
    });
    const story = v5.session.children!.find((c) => c.kind === 'snapshots')!;
    expect(story.params).toMatchObject({ 'delay-ms': 1500, 'play-on-load': true });
  });

  it('a step whose patch no longer applies to its base is said stale', async () => {
    await p.run('snapshot.add', { title: 's' });
    await p.run('scene.set-visibility', { node: one.cartoon, visible: false });
    await p.run('snapshot.add', { title: 't' });
    await p.run('scene.set-visibility', { node: one.cartoon, visible: true });
    const tree = await treeOf((await p.run<SavedFile>('session.save')).data!.bytes);
    const json = JSON.parse(sessionCodecs.json.encode(tree));
    const t = json.children.find((c: { kind: string }) => c.kind === 'snapshots').children[1];
    t.params.patch.params.base = 'not-the-base';
    const r = await p.run<{ issues: { code: string }[] }>('session.open', {
      file: {
        name: 's.molsx',
        bytes: await rezip(p, (await p.run<SavedFile>('session.save')).data!, JSON.stringify(json)),
      },
    });
    expect(r.data!.issues.map((i) => i.code)).toContain('struct.session.stale-step');
  });

  it('every snapshot and session command conforms: params, when, results, effect, undo', async () => {
    await p.run('snapshot.add', { title: 'a' });
    await p.run('snapshot.add', { title: 'b' });
    const file = (await p.run<SavedFile>('session.save')).data!;
    const cases: Record<string, object> = {
      'snapshot.add': { title: 'c' },
      'snapshot.retake': { key: 'a' },
      'snapshot.remove': { key: 'c' },
      'snapshot.move': { key: 'b', to: 0 },
      'snapshot.rename': { key: 'a', title: 'A' },
      'snapshot.set-key': { key: 'a', to: 'aa' },
      'snapshot.set-description': { key: 'aa', description: 'x' },
      'snapshot.set-duration': { key: 'aa', ms: 10 },
      'snapshot.set-camera-transition': { key: 'aa', ms: 10 },
      'snapshot.set-transition': { key: 'aa', transition: null },
      'snapshot.apply': { key: 'b' },
      'snapshot.seek': { key: 'b' },
      'snapshot.clear': {},
      'session.save': {},
      'session.open': { file: { name: file.name, bytes: file.bytes } },
      'session.clear': { confirm: true },
    };
    const skip = Object.fromEntries(
      p.plugin.commands.commands.value
        .filter((c) => !c.id.startsWith('snapshot.') && !c.id.startsWith('session.'))
        .map((c) => [c.id, 'not this feature']),
    );
    // playback runs on: its own test steps the clock
    skip['snapshot.play'] = 'plays on the clock';
    skip['snapshot.toggle-play'] = 'plays on the clock';
    const findings = await checkConformance(p.plugin, { cases, skip });
    await p.run('snapshot.stop');
    expect(findings).toEqual([]);
  });
});

/** A saved archive with its session text replaced. */
async function rezip(plugin: SceneTestPlugin, file: SavedFile, json: string): Promise<Uint8Array> {
  const { unzip, zip } = await import('@molstar/core/util/zip/zip');
  const { Task } = await import('@molstar/core/task');
  return plugin.engine.runTask(
    Task.create('rezip', async (ctx) => {
      const entries = (await unzip(ctx, file.bytes.slice().buffer)) as Record<string, Uint8Array<ArrayBuffer>>;
      entries['session.json'] = new TextEncoder().encode(json);
      return new Uint8Array(await zip(ctx, entries));
    }),
  );
}
