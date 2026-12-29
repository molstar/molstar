/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Shape } from '@molstar/model/model/shape';
import { addSphere } from '../../geo/geometry/mesh/builder/sphere.js';
import { MeshBuilder } from '../../geo/geometry/mesh/mesh-builder.js';
import { Mesh } from '../../geo/geometry/mesh/mesh.js';
import { createStubDevice } from '../../gl/_test/stub-gpu.js';
import { createWebGPUContext } from '../../gl/webgpu/context.js';
import { ShapeRepresentation } from '../../repr/shape/representation.js';
import { Camera } from '../camera.js';
import { Canvas3D, Canvas3DContext, Canvas3DParams } from '../canvas3d.js';
import { DefaultPasses } from '../passes/default-passes.js';

// A camera somebody placed is not taken away by a picture that changes (`canvas.md §1`, `Canvas3DAttribs`)

/** The center of the scene's sphere over the spheres at 0 and at 100 */
const BothAt = 42;

/** A sphere of radius 10 at `x`, `z` */
async function sphereAt(x: number, z = 0) {
  const state = MeshBuilder.createState(256, 256);
  addSphere(state, Vec3.create(x, 0, z), 10, 1);
  const color = () => Color(0x3f7fbf);
  const shape = Shape.create(
    'sphere',
    {},
    MeshBuilder.getMesh(state),
    color,
    () => 1,
    () => '',
    1,
  );
  const repr = ShapeRepresentation((_: unknown, s: Shape<Mesh>) => s, Mesh.Utils);
  await repr.createOrUpdate({}, shape).run();
  return repr;
}

const open: (() => void)[] = [];
afterEach(() => {
  for (const dispose of open.splice(0)) dispose();
});

function setup(keepPlacedCamera = true) {
  const graphics = createWebGPUContext(createStubDevice(), {
    width: 64,
    height: 64,
    drawsInBundles: true,
    fragDepthInBundles: true,
    viewportOutsideTarget: true,
  });
  const context = Canvas3DContext.fromGraphicsWithoutCanvas(
    graphics,
    new DefaultAssetManager(),
    {},
    { passes: DefaultPasses },
  );
  const { camera } = PD.getDefaultValues(Canvas3DParams);
  // no helpers: the scale line draws text, which Node has no canvas for
  const off = { name: 'off' as const, params: {} };
  const props = { cameraResetDurationMs: 0, camera: { ...camera, helper: { axes: off, scale: off } } };
  const canvas = Canvas3D.create(context, props, { keepPlacedCamera });
  open.push(() => {
    canvas.dispose();
    context.dispose();
  });
  const target = () => Math.round(canvas.camera.getSettledSnapshot().target[0]) + 0;
  return {
    canvas,
    target,
    /** the camera's target once `change` is committed */
    after: (change: () => void) => {
      change();
      canvas.commit(true);
      return target();
    },
    place: () => {
      canvas.requestCameraReset({
        snapshot: { target: Vec3.create(3, 0, 0), position: Vec3.create(3, 0, 40), radius: 12 },
      });
      canvas.commit(true);
      expect(target()).toBe(3);
    },
  };
}

describe('a placed camera', () => {
  it('a first load is framed, and what comes beside it while nobody placed the camera', async () => {
    const { canvas, after } = setup();
    const [a, b] = [await sphereAt(0), await sphereAt(100)];
    expect(after(() => canvas.add(a))).toBe(0);
    expect(after(() => canvas.add(b))).toBe(BothAt);
  });

  it('stays as something comes or moves out of the old bounds: a view set, a person’s own move', async () => {
    const [a, b, c] = [await sphereAt(0), await sphereAt(100), await sphereAt(200)];
    const s = setup();
    s.after(() => s.canvas.add(a));
    s.place();
    expect(s.after(() => s.canvas.add(b))).toBe(3);
    const moved = () => {
      a.setState({ transform: Mat4.fromTranslation(Mat4(), Vec3.create(-300, 0, 0)) });
      s.canvas.update(a);
    };
    expect(s.after(moved)).toBe(3);

    // fitted again on purpose: the camera is the scene's; then a person turns it
    s.canvas.requestCameraReset();
    s.canvas.commit(true);
    const fitted = s.target();
    expect(fitted).not.toBe(3);
    s.canvas.camera.placed();
    expect(s.after(() => s.canvas.add(c))).toBe(fitted);
  });

  it('what runs on places nothing', async () => {
    const { canvas, after } = setup();
    const [a, b] = [await sphereAt(0), await sphereAt(100)];
    after(() => canvas.add(a));
    canvas.requestCameraReset({ snapshot: canvas.camera.getSnapshot(), durationMs: 0, runsOn: true });
    canvas.commit(true);
    expect(after(() => canvas.add(b))).toBe(BothAt);
  });

  it('a scene cleared and loaded again is framed; so is one replaced by another elsewhere, new beside old first', async () => {
    const [a, b, c] = [await sphereAt(0), await sphereAt(100), await sphereAt(500)];
    const { canvas, after, place } = setup();
    after(() => canvas.add(a));
    place();
    after(() => canvas.remove(a));
    expect(after(() => canvas.add(b))).toBe(100);

    canvas.camera.placed();
    expect(after(() => canvas.add(c))).toBe(100);
    expect(after(() => canvas.remove(b))).toBe(500);

    canvas.camera.placed();
    expect(
      after(() => {
        canvas.clear();
        canvas.add(a);
      }),
    ).toBe(0);
  });

  it('stays over what is drawn anew where it was, and as something comes beside that', async () => {
    const [a, anew, b] = [await sphereAt(0), await sphereAt(0), await sphereAt(100)];
    const { canvas, after, place } = setup();
    after(() => canvas.add(a));
    place();
    const redraw = () => {
      canvas.remove(a);
      canvas.add(anew);
    };
    expect(after(redraw)).toBe(3);
    expect(after(() => canvas.add(b))).toBe(3);
  });

  it('stays over what goes and comes back where it was, the scene empty between', async () => {
    const [a, anew, b] = [await sphereAt(0), await sphereAt(0), await sphereAt(100)];
    const { canvas, after, place } = setup();
    after(() => canvas.add(a));
    place();
    after(() => canvas.remove(a));
    expect(after(() => canvas.add(anew))).toBe(3);
    expect(after(() => canvas.add(b))).toBe(3);
  });

  it('a view that fits the whole scene is no view chosen of it', async () => {
    const { canvas, after } = setup();
    const [a, b] = [await sphereAt(0), await sphereAt(100)];
    after(() => canvas.add(a));
    canvas.requestCameraReset({ snapshot: canvas.camera.getFocus(Vec3.create(0, 0, 0), 14), fits: true });
    canvas.commit(true);
    expect(after(() => canvas.add(b))).toBe(BothAt);
  });

  it('only what is visible holds it: over something hidden, what comes is framed; shown again, it holds it', async () => {
    const [a, b, c] = [await sphereAt(0), await sphereAt(100), await sphereAt(200)];
    const { canvas, after, place } = setup();
    const show = (visible: boolean) => () => {
      a.setState({ visible });
      canvas.syncVisibility();
    };
    after(() => canvas.add(a));
    place();
    expect(after(show(false))).toBe(3);
    expect(after(show(true))).toBe(3);
    expect(after(() => canvas.add(b))).toBe(3);
    after(() => canvas.remove(b));
    after(show(false));
    expect(after(() => canvas.add(c))).toBe(200);
  });

  it('what comes during an eased move is framed once that ends, where nobody placed the camera', async () => {
    const [a, b, c] = [await sphereAt(0), await sphereAt(100), await sphereAt(500)];
    const { canvas, after, target } = setup();
    let time = 0;
    const frames = (n: number) => {
      for (let i = 0; i < n; i++) canvas.tick((time += 100) as never, { manualDraw: true });
    };
    after(() => canvas.add(a));
    frames(2);
    canvas.requestCameraReset({ durationMs: 1000 });
    frames(3);
    expect(after(() => canvas.add(b))).toBe(0);
    frames(3);
    expect([canvas.camera.transition.inTransition, target()]).toEqual([true, 0]);
    frames(12);
    expect(target()).toBe(BothAt);

    // placed meanwhile, by the move or by a person: it stays
    canvas.requestCameraReset({
      snapshot: { target: Vec3.create(3, 0, 0), position: Vec3.create(3, 0, 40), radius: 12 },
      durationMs: 1000,
    });
    frames(3);
    canvas.add(c);
    frames(20);
    expect(target()).toBe(3);
  });

  it('the wheel reaches as far as the scene does, the camera unmoved', async () => {
    const [a, b] = [await sphereAt(0), await sphereAt(300)];
    const { canvas, after, place } = setup();
    const reach = () => canvas.props.trackball.maxDistance;
    after(() => canvas.add(a));
    place();
    const [near, view] = [reach(), canvas.camera.getSnapshot()];
    after(() => canvas.add(b));
    expect(reach()).toBeGreaterThan(near * 5);
    expect(canvas.camera.getSnapshot()).toMatchObject({ position: view.position, target: view.target });
    // never nearer than the camera is: that would move it
    canvas.camera.setState({ position: Vec3.create(3, 0, 1000) }, 0);
    after(() => canvas.remove(b));
    expect(reach()).toBeCloseTo(1000, 0);
  });

  describe('the depth it clips by', () => {
    /** Whether a sphere at `z` is between the near and the far plane */
    const isDrawn = ({ canvas }: ReturnType<typeof setup>, z: number) => {
      const { near, far } = Camera.getClipDistances(canvas.camera.state);
      const depth = canvas.camera.state.position[2] - z;
      return near <= depth - 10 && far >= depth + 10;
    };
    const back = { position: Vec3.create(0, 0, 400), target: Vec3.create(0, 0, 0) };

    it('follows the scene, the view as it is, and goes back with it', async () => {
      const [a, far, near] = [await sphereAt(0), await sphereAt(0, -200), await sphereAt(0, 250)];
      const s = setup();
      s.after(() => s.canvas.add(a));
      s.canvas.camera.setState(back, 0);
      const { radius } = s.canvas.camera.state;
      s.after(() => s.canvas.add(far));
      s.after(() => s.canvas.add(near));
      expect([isDrawn(s, 0), isDrawn(s, -200), isDrawn(s, 250)]).toEqual([true, true, true]);
      expect(s.canvas.camera.state).toMatchObject(back);
      // no clipping of anybody's, also as all the props are written back
      expect(s.canvas.props.cameraClipping.radius).toBe(0);
      s.canvas.setProps(s.canvas.props);
      expect([isDrawn(s, -200), isDrawn(s, 250)]).toEqual([true, true]);
      s.after(() => s.canvas.remove(far));
      s.after(() => s.canvas.remove(near));
      expect(s.canvas.camera.state.radius).toBeCloseTo(radius, 3);
    });

    it('a person’s own clipping and a focus’s stay', async () => {
      for (const own of [5, 3]) {
        const [a, far] = [await sphereAt(0), await sphereAt(0, -200)];
        const s = setup();
        s.after(() => s.canvas.add(a));
        if (own === 5) s.canvas.setProps({ cameraClipping: { radius: 50 } });
        s.canvas.camera.setState(own === 5 ? back : { ...back, radius: own }, 0);
        const { radius } = s.canvas.camera.state;
        expect(radius).toBeLessThan(7);
        s.after(() => s.canvas.add(far));
        expect(s.canvas.camera.state.radius).toBe(radius);
        expect(s.canvas.clipsWhatComes).toBe(true);
      }
    });
  });

  it('says whether the camera is placed', async () => {
    const a = await sphereAt(0);
    const { canvas, after, place } = setup();
    after(() => canvas.add(a));
    expect(canvas.isCameraPlaced).toBe(false);
    place();
    expect(canvas.isCameraPlaced).toBe(true);
    canvas.requestCameraReset();
    expect(canvas.isCameraPlaced).toBe(false);
  });

  it('without the attribute, new content out of view resets it, as in v5', async () => {
    const { canvas, after, place } = setup(false);
    const [a, b] = [await sphereAt(0), await sphereAt(100)];
    after(() => canvas.add(a));
    place();
    expect(after(() => canvas.add(b))).toBe(BothAt);
  });
});
