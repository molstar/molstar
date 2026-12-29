/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import { Color } from '@molstar/core/util/color';
import type { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Shape } from '@molstar/model/model/shape';
import { addSphere } from '../../geo/geometry/mesh/builder/sphere.js';
import { MeshBuilder } from '../../geo/geometry/mesh/mesh-builder.js';
import { Mesh } from '../../geo/geometry/mesh/mesh.js';
import { createStubDevice } from '../../gl/_test/stub-gpu.js';
import { createWebGPUContext } from '../../gl/webgpu/context.js';
import { ShapeRepresentation } from '../../repr/shape/representation.js';
import { Canvas3D, Canvas3DContext, Canvas3DParams } from '../canvas3d.js';
import { DefaultPasses } from '../passes/default-passes.js';

/** A sphere as a shape representation */
async function createSphere(props: Partial<PD.Values<Mesh.Params>> = {}) {
  const state = MeshBuilder.createState(256, 256);
  addSphere(state, Vec3.create(0, 0, 0), 1, 1);
  const mesh = MeshBuilder.getMesh(state);
  const shape = Shape.create(
    'sphere',
    {},
    mesh,
    () => Color(0x3f7fbf),
    () => 1,
    () => '',
    1,
  );
  const repr = ShapeRepresentation((_: unknown, s: Shape<Mesh>) => s, Mesh.Utils);
  await repr.createOrUpdate(props, shape).run();
  return repr;
}

type Sphere = Awaited<ReturnType<typeof createSphere>>;

/** A canvas of a transparent sphere on a device that accepts every call: what is planned and drawn, not the pixels */
async function setup() {
  const size = 64;
  const graphics = createWebGPUContext(createStubDevice(), {
    width: size,
    height: size,
    // the device probes these by drawing and reading back, which a stub can't
    drawsInBundles: true,
    fragDepthInBundles: true,
    viewportOutsideTarget: true,
  });
  const context = Canvas3DContext.fromGraphicsWithoutCanvas(
    graphics,
    new DefaultAssetManager(),
    { transparency: 'blended' },
    { passes: DefaultPasses },
  );
  const { camera, multiSample, illumination } = PD.getDefaultValues(Canvas3DParams);
  // no helpers of the screen layer: they draw with the overlay's pass
  const off = { name: 'off' as const, params: {} };
  const canvas = Canvas3D.create(context, {
    camera: { ...camera, helper: { axes: off, scale: off } },
    multiSample: { ...multiSample, mode: 'off' },
    illumination: { ...illumination, enabled: false },
  });
  const ready = () => graphics.resources.pending.whenReady();

  let time = 0;
  /** the labels of the passes of the next frame, and the draws it skipped (a pipeline not compiled yet) */
  const frame = () => {
    const { skippedDraws } = graphics.stats;
    const begin = vi.spyOn(graphics, 'beginRenderPass');
    canvas.requestDraw();
    canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
    const passes = begin.mock.calls.map((c) => c[1]?.label);
    begin.mockRestore();
    return { passes, skipped: graphics.stats.skippedDraws - skippedDraws };
  };
  /** frames until nothing compiles: the frames of the scene as it is */
  const settle = async () => {
    for (let i = 0; i < 20; ++i) {
      const { passes, skipped } = frame();
      await ready();
      if (i > 1 && skipped === 0 && passes.length > 0) return passes;
    }
    throw new Error('the frames do not settle');
  };
  /** the next frame drawn, after those held for what it needs */
  const nextFrame = async () => {
    for (let i = 0; i < 5; ++i) {
      const next = frame();
      if (next.passes.length > 0) return next;
      await ready();
    }
    throw new Error('no frame is drawn');
  };
  const show = (repr: Sphere, state: Parameters<Sphere['setState']>[0]) => {
    repr.setState(state);
    canvas.update(repr);
  };

  canvas.add(await createSphere({ alpha: 0.5 }));
  canvas.commit(true);
  canvas.requestCameraReset({ durationMs: 0 });
  /** the passes of a frame without an object in the overlay */
  const without = await settle();
  const dispose = () => {
    canvas.dispose();
    context.dispose();
  };
  return { canvas, frame, settle, nextFrame, ready, show, without, dispose };
}

describe('the overlay of a transparent scene', () => {
  let canvas: Canvas3D;
  let s: Awaited<ReturnType<typeof setup>>;
  // a context each: nothing compiled by another test
  beforeEach(async () => {
    s = await setup();
    canvas = s.canvas;
  });
  afterEach(() => s.dispose());

  it('a frame with an object that draws nothing runs the passes of one without it; shown, it draws in the first', async () => {
    const { frame, settle, nextFrame, show, without } = s;
    expect(without).not.toContain('overlay');
    expect(without).not.toContain('transparent depth');

    const gizmo = await createSphere();
    gizmo.setState({ layer: 'overlay', visible: false });
    canvas.add(gizmo);
    canvas.commit(true);
    expect(await settle()).toEqual(without);

    // shown: its first frame whole, with the scene's transparent depth its occlusion reads
    show(gizmo, { visible: true });
    const shown = await nextFrame();
    expect(shown.skipped).toBe(0);
    expect(shown.passes).toEqual(expect.arrayContaining(['overlay', 'transparent depth']));

    // hidden again, the frames of before at once
    show(gizmo, { visible: false });
    expect(frame()).toEqual({ passes: without, skipped: 0 });
    // and shown again: nothing prepared anew, no frame held
    show(gizmo, { visible: true });
    expect(frame()).toEqual(shown);

    // an alpha of 0 draws nothing either
    await gizmo.createOrUpdate({ alpha: 0 }).run();
    canvas.update(gizmo);
    expect(await settle()).toEqual(without);
  });

  it('shown in the tick of a commit of the scene, before anything was prepared, its first frame is whole', async () => {
    const { frame, nextFrame, ready, show } = s;
    const gizmo = await createSphere();
    gizmo.setState({ layer: 'overlay', visible: false });
    const other = await createSphere({ alpha: 0.5 });
    // no warm-up in idle time: the frames with the overlay not prepared before it is shown
    canvas.setAttribs({ warmUp: false });
    canvas.add(gizmo);
    canvas.commit(true);
    frame();
    await ready();
    show(gizmo, { visible: true });
    canvas.add(other);
    const shown = await nextFrame();
    expect(shown.skipped).toBe(0);
    expect(shown.passes).toContain('overlay');
  });

  it("an object only picked draws no pass, unless its picking reads the scene's depths of the last draw", async () => {
    const { settle, show, without } = s;
    const hit = await createSphere();
    hit.setState({ layer: 'overlay', pickOnly: true, occludedAlpha: 1 });
    canvas.add(hit);
    canvas.commit(true);
    expect(await settle()).toEqual(without);
    show(hit, { occludedAlpha: 0 });
    expect(await settle()).toEqual(expect.arrayContaining(['overlay', 'transparent depth']));
  });
});
