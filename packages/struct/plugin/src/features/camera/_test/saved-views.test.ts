/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `camera.save-view` (plugin › Canvas › Camera, Saved views): a named camera in the document, restored by
// `camera.set`; a name again replaces it; undone and redone with the history.

import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import { load1cbs, type SceneTestPlugin, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import { standInCanvasHost } from '../../canvas/_test/stand-in.js';
import type { SavedFile } from '../../../session/types.js';
import type { SavedView } from '../model.js';

let p: SceneTestPlugin;
let standIn: ReturnType<typeof standInCanvasHost>;
beforeEach(async () => {
  // the minimal spec's camera: no other feature needed
  p = await sceneTestPlugin();
  await load1cbs(p.engine);
  standIn = standInCanvasHost();
  await p.plugin.attachCanvas(standIn.host);
  await p.settle();
});
afterEach(() => p.dispose());

const views = () => p.models.savedViews.value;
const steps = () => p.models.history.steps.value.length;
const at = () => [...standIn.canvas3d.camera.getSnapshot().position];

describe('camera.save-view', () => {
  it('keeps the camera under a name, one step; camera.set restores it', async () => {
    const before = steps();
    const r = await p.run<SavedView>('camera.save-view', { name: 'Front' });
    expect(r.message).toBe("Saved the view 'Front'");
    expect(steps()).toBe(before + 1);
    expect(views().map((v) => v.name)).toEqual(['Front']);
    const front = at();
    await p.run('camera.set', { camera: { position: [0, 50, 0] } });
    expect(at()).not.toEqual(front);
    await p.run('camera.set', { camera: r.data!.camera });
    expect(at()).toEqual(front);
  });

  it('a name reused replaces its camera; the same camera again changes nothing', async () => {
    await p.run('camera.save-view', { name: 'Front' });
    expect((await p.run('camera.save-view', { name: 'Front' })).changed).toBe(false);
    await p.run('camera.set', { camera: { position: [0, 50, 0] } });
    const r = await p.run<SavedView>('camera.save-view', { name: ' Front ' });
    expect(r.message).toBe("Replaced the view 'Front'");
    expect(views()).toHaveLength(1);
    expect(views()[0].camera.position).toEqual([0, 50, 0]);
  });

  it('undo takes a saved view back, redo keeps it again; a replaced one comes back as it was', async () => {
    await p.run('camera.save-view', { name: 'Front' });
    const first = views()[0];
    await p.run('camera.set', { camera: { position: [0, 50, 0] } });
    await p.run('camera.save-view', { name: 'Front' });
    await p.run('history.undo');
    expect(views()).toEqual([first]);
    await p.run('history.undo');
    expect(views()).toEqual([]);
    await p.run('history.redo');
    expect(views()).toEqual([first]);
  });

  it('a saved session keeps them by any name', async () => {
    for (const name of ['From the front', 'r_1', 'α (2)']) await p.run('camera.save-view', { name });
    const saved = views();
    const file = (await p.run<SavedFile>('session.save', { form: 'archive' })).data!;
    await p.run('camera.save-view', { name: 'Later' });
    await p.run('session.open', { data: file.bytes, confirm: true });
    expect(views().map((v) => v.name)).toEqual(saved.map((v) => v.name));
    expect(views()[0].camera.position).toEqual(saved[0].camera.position);
  });

  it('a name is required; another view is not found', async () => {
    await expect(p.run('camera.save-view', { name: '  ' })).rejects.toMatchObject({ code: 'invalid' });
    await expect(p.run('camera.save-view', { name: 'Side', view: 'side' })).rejects.toMatchObject({
      code: 'struct.view.not-found',
    });
    expect(views()).toEqual([]);
  });
});
