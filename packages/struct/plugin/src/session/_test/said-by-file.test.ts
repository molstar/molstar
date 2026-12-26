/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { InteractivityManager } from '@molstar/engine/state/manager/interactivity';
import { StructureComponentManager } from '@molstar/engine/state/manager/structure/component';
import { another } from '../../features/canvas/_test/sides.js';
import type { StructPluginInternals } from '../../plugin.js';
import { DefaultStructPluginSpec } from '../../spec-default.js';
import { testStructPlugin } from '../../testing.js';

// What a session's file says of a step's document and of the scene's options (plugin › Session › Archive, Opening).

let p: StructPluginInternals | undefined;
afterEach(async () => {
  await p?.dispose();
  p = undefined;
});

async function make() {
  p = (await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
  })) as StructPluginInternals;
  const plugin = p;
  const run = async (id: string, args: object = {}) => {
    const r = await plugin.commands.run(id as never, args as never, { origin: 'person' });
    return r.ok ? { value: r.value as any } : { code: r.detail?.code, message: r.message };
  };
  const { snapshot, structure, interactivity } = plugin.host.engine.managers;
  const options = () => JSON.parse(JSON.stringify([structure.component.state.options, interactivity.props]));
  return { plugin, run, snapshot, options, engine: plugin.host.engine };
}

const step = (params: object) => ({
  kind: 'step',
  id: 'a',
  params: { title: 'a', ...params },
  children: [{ kind: 'data' }],
});
const session = (scene: object, steps: object[] = []) => ({
  data: JSON.stringify({
    kind: 'session',
    params: { version: '1.0.0' },
    children: [
      { kind: 'data' },
      { kind: 'scene', params: scene },
      ...(steps.length ? [{ kind: 'snapshots', children: steps }] : []),
    ],
  }),
});

describe('where a step’s document is from', () => {
  const add = (snapshot: Awaited<ReturnType<typeof make>>['snapshot'], sourceUrl: unknown) =>
    snapshot.add({ timestamp: 0, key: 'a', snapshot: { id: 'x' as never }, sourceUrl: sourceUrl as string });
  const saved = async (run: Awaited<ReturnType<typeof make>>['run']) => {
    const { value } = await run('session.save', { form: 'tree' });
    return { text: new TextDecoder().decode(value.bytes), codes: value.issues.map((i: { code: string }) => i.code) };
  };

  it('is saved as any address: its key kept and said, a password not written, a doubtful one said', async () => {
    const { run, snapshot } = await make();
    add(snapshot, 'https://u:PASS@files.test/s.mvsj?token=SECRET');
    const keyed = await saved(run);
    expect(keyed.text).toContain('https://files.test/s.mvsj?token=SECRET');
    expect(keyed.text).not.toContain('PASS');
    expect(keyed.codes).toContain('struct.session.access-key');
    expect(keyed.codes).toContain('struct.session.password-left-out');
    snapshot.clear();
    add(snapshot, 'https://p.test/?q=a:PASS@files.test');
    expect((await saved(run)).codes).toContain('struct.session.password-kept');
  });

  it('is asked for by nothing as the session opens', async () => {
    const { run, plugin } = await make();
    const r = await run('session.open', session({}, [step({ source: 'https://elsewhere.test/s.mvsj' })]));
    expect(r.code).toBeUndefined();
    expect(plugin.models.snapshots.sourceUrl).toBeUndefined();
    expect(plugin.host.engine.managers.snapshot.state.entries.get(0)!.sourceUrl).toBe('https://elsewhere.test/s.mvsj');
  });

  it('of another kind is refused in words, a session’s and a v5 file’s', async () => {
    const { run, snapshot, engine } = await make();
    const own = await run('session.open', session({}, [step({ source: 5 })]));
    expect(own.code).toBe('struct.session.invalid');
    const { id: _, ...data } = engine.state.getSnapshot({ camera: false } as never);
    const entry = (id: string) => ({ timestamp: 1, key: id, snapshot: { ...data, id }, sourceUrl: 5 });
    const state = {
      version: '5.0.0',
      timestamp: 1,
      current: 'x',
      playback: { isPlaying: false, nextSnapshotDelayInMs: 1 },
      entries: [entry('x'), entry('y')],
    };
    const v5 = await run('session.open', { data: JSON.stringify(state) });
    expect(v5.code).toBe('struct.session.invalid');
    expect(snapshot.state.entries.size).toBe(0);
  });
});

describe('what of a step is not what it says', () => {
  it.each([
    ['animation', { current: {} }],
    ['animation', { state: { params: { current: 5 }, animationState: 'playing' } }],
    ['camera', { current: 'far' }],
    ['custom', 'abc'],
    ['onLoadMarkdownCommands', 5],
  ])('%s %j: left out of that step, and said', async (field, value) => {
    const { run, snapshot } = await make();
    const r = await run('session.open', session({}, [step({ engine: { [field]: value } })]));
    expect(r.code).toBeUndefined();
    const said = r.value.issues.find((i: { code: string }) => i.code === 'struct.session.step-part');
    expect(said.message).toContain(field);
    expect(said.message).toContain("'a'");
    expect(Object.keys(snapshot.state.entries.get(0)!.snapshot)).not.toContain(field);
    expect((await run('snapshot.apply', { key: 'a' })).code).toBeUndefined();
  });
});

describe('the scene’s options', () => {
  const Options = PD.Group(StructureComponentManager.OptionsParams) as PD.Any;
  const Interactivity = PD.Group(InteractivityManager.Params) as PD.Any;

  it('every value of theirs is taken, and gone once cleared; undone, there again', async () => {
    const { run, options } = await make();
    const was = options();
    const clip = {
      type: 'sphere',
      invert: true,
      position: [1, 2, 3],
      rotation: { axis: [0, 1, 0], angle: 30 },
      scale: [4, 5, 6],
      transform: [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 7, 8, 9, 1],
    };
    const components = {
      ...another(Options, was[0]),
      clipObjects: { variant: 'instance', objects: Array(30).fill(clip) },
    };
    await run('session.open', session({ components, interactivity: another(Interactivity, was[1]) }, [step({})]));
    const [now, picks] = options();
    expect(now.clipObjects.objects).toHaveLength(30);
    expect(now.clipObjects.objects[0]).toMatchObject(clip);
    for (const k of Object.keys(components)) if (k !== 'clipObjects') expect(now[k], k).toEqual((components as any)[k]);
    expect(picks).not.toEqual(was[1]);
    await run('session.clear', { confirm: true });
    expect(options()).toEqual(was);
    await run('history.undo');
    expect(options()).toEqual([now, picks]);
    await run('history.undo');
    expect(options()).toEqual(was);
  });

  it('what the person sets is theirs where the session has it already', async () => {
    const { run, options } = await make();
    const { variant } = options()[0].clipObjects;
    const other = variant === 'pixel' ? 'instance' : 'pixel';
    const components = {
      ignoreLight: true,
      visualQuality: 'high',
      solidSurface: false,
      clipObjects: { variant: other, objects: [{ type: 'plane' }] },
    };
    await run('session.open', session({ components }));
    const { objects } = options()[0].clipObjects;
    expect(objects).toHaveLength(1);
    await run('look.set', { values: { ignoreLight: true } });
    await run('clipping.settings', { variant: other, solidSurface: false });
    await run('session.clear', { confirm: true });
    const [left] = options();
    expect(left).toMatchObject({
      ignoreLight: true,
      solidSurface: false,
      clipObjects: { variant: other, objects: [] },
    });
    expect(left.visualQuality).not.toBe('high');
  });

  it('a look reset is the person’s too', async () => {
    const { run, options } = await make();
    const was = options();
    await run('look.set', { values: { quality: 'low' } });
    await run('session.open', session({ components: was[0] }));
    await run('look.reset');
    await run('session.clear', { confirm: true });
    expect(options()).toEqual(was);
  });

  it('what the person set stays as a session’s goes', async () => {
    const { run, options } = await make();
    await run('look.set', { values: { quality: 'low' } });
    const [own] = options();
    expect(own.visualQuality).toBe('low');
    await run('session.open', session({ components: { ignoreLight: true, visualQuality: 'high' } }));
    expect(options()[0]).toMatchObject({ ignoreLight: true, visualQuality: 'high' });
    await run('look.set', { values: { hydrogens: 'hide-all' } });
    await run('session.clear', { confirm: true });
    expect(options()[0]).toEqual({ ...own, hydrogens: 'hide-all' });
  });

  it.each(['abc', { visualQuality: 5, ignoreLight: 'yes', clipObjects: { objects: [5] }, canvas3d: {} }])(
    'what is none is not taken: %j',
    async (bad) => {
      const { run, options } = await make();
      const was = options();
      const engine = { structureComponentManager: { options: bad }, interactivity: { props: bad } };
      const r = await run('session.open', session({ components: bad, interactivity: bad }, [step({ engine })]));
      expect(r.code).toBeUndefined();
      expect(options()).toEqual(was);
      expect((await run('snapshot.apply', { key: 'a' })).code).toBeUndefined();
      expect(options()).toEqual(was);
    },
  );
});
