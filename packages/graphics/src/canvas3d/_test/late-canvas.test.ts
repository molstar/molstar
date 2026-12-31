/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { createStubDevice } from '../../gl/_test/stub-gpu.js';
import { createWebGPUContext } from '../../gl/webgpu/context.js';
import { Canvas3D, Canvas3DContext, Canvas3DParams, type PartialCanvas3DProps } from '../canvas3d.js';
import { DefaultPasses } from '../passes/default-passes.js';

// A canvas sized after its context was made and before its `Canvas3D`: the passes are sized at the `Canvas3D`'s
// creation (`canvas.md §1`)

/** A context whose passes took the size 300 × 150, then `Canvas3D.create` with the drawing buffer at `size` */
function setup(size: { width: number; height: number }, props: PartialCanvas3DProps = {}) {
  const graphics = createWebGPUContext(createStubDevice(), { width: 300, height: 150 });
  const context = Canvas3DContext.fromGraphicsWithoutCanvas(
    graphics,
    new DefaultAssetManager(),
    {},
    { passes: DefaultPasses },
  );
  vi.spyOn(graphics, 'getDrawingBufferSize').mockReturnValue(size);
  const updateSize = vi.spyOn(context.passes, 'updateSize');
  const { camera } = PD.getDefaultValues(Canvas3DParams);
  // no helpers: the scale line draws text, which Node has no canvas for
  const off = { name: 'off' as const, params: {} };
  const canvas = Canvas3D.create(context, {
    camera: { ...camera, helper: { axes: off, scale: off } },
    ...props,
  });
  return {
    canvas,
    passes: context.passes,
    updateSize,
    dispose: () => {
      canvas.dispose();
      context.dispose();
    },
  };
}

describe('a Canvas3D made after its canvas was sized', () => {
  it('has the targets of the new size, with no handleResize', () => {
    const { passes, dispose } = setup({ width: 600, height: 400 });
    expect(passes.draw.colorTarget.getWidth()).toBe(600);
    expect(passes.draw.colorTarget.getHeight()).toBe(400);
    dispose();
  });

  it('does not touch the passes where the size is the one they have', () => {
    // (another view may share them)
    const { updateSize, dispose } = setup({ width: 300, height: 150 });
    expect(updateSize).not.toHaveBeenCalled();
    dispose();
  });
});

describe('a Canvas3D made with a part of its props', () => {
  const size = { width: 300, height: 150 };
  const defaults = PD.getDefaultValues(Canvas3DParams);

  it('has the defaults for what is left out of a group, as `setProps` leaves it', () => {
    const { canvas, dispose } = setup(size, {
      renderer: { ambientIntensity: 0.7 },
      multiSample: { sampleLevel: 3 },
      marking: { enabled: false },
      cameraClipping: { radius: 40 },
    });
    const { renderer, multiSample, marking, cameraClipping } = canvas.props;
    expect(renderer.ambientIntensity).toBe(0.7);
    expect(renderer.light).toEqual(defaults.renderer.light);
    expect(multiSample).toEqual({ ...defaults.multiSample, sampleLevel: 3 });
    expect(marking).toEqual({ ...defaults.marking, enabled: false });
    expect(cameraClipping.minNear).toBe(defaults.cameraClipping.minNear);
    canvas.commit(true);
    dispose();
  });

  it('takes a group given as undefined as one left out', () => {
    const { canvas, dispose } = setup(size, { renderer: undefined, trackball: undefined });
    expect(canvas.props.renderer.light).toEqual(defaults.renderer.light);
    dispose();
  });
});
