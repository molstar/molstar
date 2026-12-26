/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Canvas3DContext, Canvas3DParams } from '@molstar/graphics/canvas3d/canvas3d';
import { another, ofSide } from '../../features/canvas/_test/sides.js';
import { standInCanvasHost } from '../../features/canvas/_test/stand-in.js';
import { DeviceParams } from '../../features/canvas/device.js';
import type { StructPluginInternals } from '../../plugin.js';
import { DefaultStructPluginSpec } from '../../spec-default.js';
import { testStructPlugin } from '../../testing.js';

// The device is the person's (plugin › Canvas › Look and device, The session): no file changes it.

let p: StructPluginInternals | undefined;
afterEach(async () => {
  await p?.dispose();
  p = undefined;
});

const Canvas = PD.Group(Canvas3DParams) as PD.Any;

/** Every canvas prop, every item of the context and every device setting other than it is, and no behaviors. */
const hostile = (now: object) => {
  const props = another(Canvas, now);
  return {
    canvas3d: { props, ownBackground: true },
    canvas3dContext: { props: another(PD.Group(Canvas3DContext.Params) as PD.Any) },
    behaviour: { tree: { transforms: [] } },
    device: another(PD.Group(DeviceParams) as PD.Any),
    ...props,
  };
};

async function opened() {
  p = (await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
  })) as StructPluginInternals;
  const plugin = p;
  const view = standInCanvasHost();
  await plugin.attachCanvas(view.host);
  await plugin.settle();
  const run = async (id: string, args: object = {}) => {
    const r = await plugin.commands.run(id as never, args as never, { origin: 'person' });
    if (!r.ok) throw new Error(r.message);
    await plugin.settle();
  };
  const { engine } = plugin.host;
  const now = () =>
    JSON.parse(
      JSON.stringify({
        canvas: ofSide(view.props, 'device'),
        context: view.contextProps,
        settings: plugin.models.settings.group('device').value,
        behaviors: [...engine.state.behaviors.tree.transforms.values()].map((t) => [t.ref, t.transformer.id, t.params]),
      }),
    );
  return { plugin, run, now, view, engine };
}

describe('the device, whatever a session says', () => {
  it('every prop of the canvas has another value to say', () => {
    const than = PD.getDefaultValues(Canvas3DParams);
    const device = Object.entries(ofSide(than, 'device'));
    const other = ofSide(another(Canvas, than), 'device');
    expect(device.length).toBeGreaterThan(10);
    for (const [k, v] of device) if (JSON.stringify(v) !== '{}') expect(other[k], k).not.toEqual(v);
  });

  it('is as it was once opened, at each step and frame, and cleared, the behaviors too', async () => {
    const { plugin, run, now, view, engine } = await opened();
    const was = now();
    const bad = hostile(view.props);
    const step = (key: string) => ({
      kind: 'step',
      id: key,
      params: {
        title: key,
        engine: { ...bad, custom: { 'struct:canvas-look': { main: bad } } },
        transition: { ...bad, frames: [{ durationInMs: 10, ...bad, data: { kind: 'data' } }] },
      },
      children: [{ kind: 'data' }],
    });
    const root = {
      kind: 'session',
      params: { version: '1.0.0' },
      children: [
        { kind: 'data' },
        { kind: 'scene', children: [{ kind: 'look', id: 'main', params: { props: bad } }] },
        { kind: 'snapshots', children: [step('a'), step('b')] },
      ],
    };
    await run('session.open', { data: JSON.stringify(root) });
    expect(now(), 'opened').toEqual(was);
    const steps = engine.managers.snapshot.state.entries.toArray();
    expect(steps).toHaveLength(2);
    for (const { key, snapshot } of steps) {
      await engine.state.setSnapshot(snapshot);
      await plugin.settle();
      expect(now(), `step ${key}`).toEqual(was);
      // (what is the look's is taken: the frame says something)
      expect(snapshot.transition?.frames[0].canvas3d?.props).toBeTruthy();
      await engine.state.setAnimationSnapshot(snapshot, 0);
      await plugin.settle();
      expect(now(), `the frame of ${key}`).toEqual(was);
      expect(Number(view.props.renderer.backgroundColor)).toBe(Number(bad.renderer.backgroundColor));
    }
    await run('session.clear', { confirm: true });
    expect(now(), 'cleared').toEqual(was);
  });
});
