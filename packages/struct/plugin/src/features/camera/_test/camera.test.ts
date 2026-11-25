/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import { load1cbs, type SceneTestPlugin, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import type { CameraState } from '../index.js';

let p: SceneTestPlugin;
let one: Awaited<ReturnType<typeof load1cbs>>;
// each test on a plugin of its own: the camera's history is the commands'
beforeEach(async () => {
  p = await sceneTestPlugin();
  one = await load1cbs(p.engine);
});
afterEach(() => p.dispose());

const Home: Partial<Camera.Snapshot> = { position: Vec3.create(0, 0, 100), target: Vec3.create(0, 0, 0), radius: 50 };

/** The engine's canvas as the camera commands use it: a real camera, a reset applied at once (no frames). */
function standInCanvas() {
  const camera = new Camera({ ...Camera.createDefaultSnapshot(), ...Home });
  let props = { camera: { mode: 'perspective' as Camera.Mode, fov: 45 } };
  const canvas = {
    camera,
    get props() {
      return props;
    },
    setProps(next: { camera: typeof props.camera }) {
      props = { ...props, ...next };
      camera.setState({ mode: next.camera.mode, fov: (next.camera.fov * Math.PI) / 180 });
    },
    requestCameraReset(o: { snapshot?: Partial<Camera.Snapshot> }) {
      camera.setState({ ...camera.getSnapshot(), ...(o.snapshot ?? Home) });
    },
  };
  return canvas;
}

function attach() {
  const canvas = standInCanvas();
  (p.engine as { canvas3d?: unknown }).canvas3d = canvas;
  return canvas;
}

function detach() {
  (p.engine as { canvas3d?: unknown }).canvas3d = undefined;
}

describe('the camera commands', () => {
  it('need a view: without one each is blocked, `when` says why', async () => {
    for (const id of [
      'camera.frame',
      'camera.reset',
      'camera.back',
      'camera.orient',
      'camera.snapshot',
      'camera.set',
    ]) {
      expect(p.plugin.commands.describe(id)).toMatchObject({ available: false, reason: 'No view is attached' });
      expect(p.command(id)!.effect).not.toBe('commit');
    }
  });

  it('frame a target, back to where the camera was; a second back has nothing (F-FOCUS-3)', async () => {
    const canvas = attach();
    try {
      const before = canvas.camera.getSnapshot();
      const r = await p.run('camera.frame', { target: 'ligand' });
      expect(r.changed).toBe(true);
      expect(Vec3.distance(canvas.camera.getSnapshot().target, before.target)).toBeGreaterThan(1);
      expect((await p.run('camera.frame', { target: 'ligand' })).changed).toBe(false);
      expect((await p.run('camera.back')).changed).toBe(true);
      expect(Vec3.distance(canvas.camera.getSnapshot().target, before.target)).toBeLessThan(1e-6);
      expect((await p.run('camera.back')).changed).toBe(false);
      await expect(p.run('camera.frame', { target: 'A:9999' })).rejects.toMatchObject({
        code: 'struct.target.not-found',
      });
      await expect(p.run('camera.frame', { view: 'side' })).rejects.toMatchObject({ code: 'struct.view.not-found' });
    } finally {
      detach();
    }
  });

  it('frames a node; resets', async () => {
    const canvas = attach();
    try {
      await p.run('camera.frame', { target: `@${one.polymer}` });
      expect(Vec3.magnitude(canvas.camera.getSnapshot().target)).toBeGreaterThan(1);
      expect((await p.run('camera.reset')).changed).toBe(true);
      expect(Vec3.magnitude(canvas.camera.getSnapshot().target)).toBe(0);
    } finally {
      detach();
    }
  });

  it('sets the projection as desired state; a snapshot reads it back; set writes it', async () => {
    const canvas = attach();
    try {
      expect((await p.run('camera.set-projection', { projection: 'orthographic' })).changed).toBe(true);
      expect((await p.run('camera.set-projection', { projection: 'orthographic' })).changed).toBe(false);
      expect(canvas.props.camera.mode).toBe('orthographic');
      const snap = (await p.run<CameraState>('camera.snapshot')).data!;
      expect(snap).toMatchObject({ projection: 'orthographic', target: [0, 0, 0] });
      expect(snap.fov).toBeCloseTo(45);
      expect((await p.run('camera.set', { camera: { target: [1, 2, 3] } })).changed).toBe(true);
      expect((await p.run<CameraState>('camera.snapshot')).data!.target).toEqual([1, 2, 3]);
      expect((await p.run('camera.set', { camera: { target: [1, 2, 3] } })).changed).toBe(false);
    } finally {
      detach();
    }
  });
});

describe('the camera without a view, or on nothing', () => {
  it('a run headless is blocked with its code', async () => {
    await expect(p.run('camera.frame')).rejects.toMatchObject({ code: 'struct.view.none', run: 'blocked' });
  });

  it('a target that selects nothing is not-found', async () => {
    attach();
    try {
      await expect(
        p.run('camera.frame', { target: '(sel.atom.atom-groups :residue-test (= atom.label_comp_id XXX))' }),
      ).rejects.toMatchObject({ code: 'struct.target.not-found' });
    } finally {
      detach();
    }
  });
});
