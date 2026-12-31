/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// @module-tag medium

// The camera a document names, on the canvas that frames by itself (graphics › Canvas): Dawn's Node bindings
// (`pnpm test:native -- webgpu`), skipped without. The rule's cases are `@molstar/graphics`' `placed-camera.test.ts`.

import { readFileSync } from 'node:fs';
import { createRequire } from 'node:module';
import { pathToFileURL } from 'node:url';
import { headlessCanvasHost } from '@molstar/engine-headless/headless-canvas-host';
import type { ExternalModules } from '@molstar/engine-headless/screenshot';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import { setCanvasModule, clearFontAtlasCache } from '@molstar/graphics/geo/geometry/text/font-atlas';
import { keepWebGPUInstances } from '@molstar/test-harness/webgpu';
import { afterAll, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { Crn, cuedPlugin, mvsj } from '../../../_test/cued-assets.js';
import { isInFrame } from '../../../load/out-of-view.js';
import type { StructPluginInternals } from '../../../plugin.js';
import { camera, part, structure } from '../../mvs/_test/document-kit.js';
// loaded on demand by the first structure: here with the file, as that takes ten times as long in a full run as alone,
// and a settle waits 30 s at most
import '../../sequence/runtime.js';

type WebGPUModule = NonNullable<ExternalModules['webgpu']>;

// as `image-webgpu.test.ts`'s
const webgpu: WebGPUModule | undefined = await (async () => {
  let module: WebGPUModule;
  try {
    try {
      module = (await import('webgpu' as string)) as WebGPUModule;
    } catch {
      module = (await import(pathToFileURL(createRequire(import.meta.url).resolve('webgpu')).href)) as WebGPUModule;
    }
  } catch {
    return undefined;
  }
  module = keepWebGPUInstances(module);
  return (await module.create([]).requestAdapter()) ? module : undefined;
})();
if (!webgpu && process.env.MOLSTAR_REQUIRE_WEBGPU) {
  throw new Error('WebGPU tests required (MOLSTAR_REQUIRE_WEBGPU) but cannot run.');
}

describe.skipIf(!webgpu)('a document that names a camera', () => {
  let p: StructPluginInternals;
  beforeAll(async () => {
    const context = {
      measureText: (text: string) => ({
        width: 10 * text.length,
        actualBoundingBoxLeft: 0,
        actualBoundingBoxRight: 10,
      }),
      clearRect() {},
      fillText() {},
      getImageData: (_x: number, _y: number, w: number, h: number) => ({ data: new Uint8ClampedArray(w * h * 4) }),
    };
    setCanvasModule({ createCanvas: () => ({ getContext: () => context }) } as never);
    ({ p } = await cuedPlugin({ file: ['files.test'] }));
    await p.attachCanvas(headlessCanvasHost({ width: 64, height: 64, backend: 'webgpu', modules: { webgpu } }));
  });
  afterAll(() => {
    p?.dispose();
    setCanvasModule(undefined);
    clearFontAtlasCache();
  });

  const target = () => {
    p.host.engine.canvas3d!.commit(true);
    return p.host.engine.canvas3d!.camera.getSettledSnapshot().target[0];
  };

  it('keeps it as something comes far from it; without the rule the canvas frames everything', async () => {
    const far = structure(Crn, [part(1)]);
    Object.assign(far.children[0].children[0], {
      children: [{ kind: 'transform', params: { translation: [400, 0, 0] } }, part(1)],
    });
    const near = structure(Crn, [part(2)]);
    const load = async (...children: object[]) => {
      const r = await p.api.data.loadMvs({ data: mvsj(...children), document: 'main', readAs: 'host' } as never);
      if (!r.ok) throw new Error(r.message);
      await p.settle();
    };
    await load(near, camera(9));
    expect(target()).toBe(9);
    await load(near, camera(9), far);
    expect(target()).toBe(9);

    await load(near, camera(9));
    expect(target()).toBe(9);
    p.host.engine.canvas3d!.setAttribs({ keepPlacedCamera: false });
    await load(near, camera(9), far);
    expect(target()).toBeGreaterThan(100);
  });

  it('cleared and the same loaded again: framed as a first load, also after a person turned it', async () => {
    const canvas = p.host.engine.canvas3d!;
    canvas.setAttribs({ keepPlacedCamera: true });
    const { roots } = p.models.scene;
    const run = async (id: string, args: object) => {
      const r = await p.commands.run(id as 'history.undo', args as never);
      if (!r.ok) throw new Error(`${id}: ${r.message}`);
      await p.settle();
      canvas.commit(true);
    };
    const clear = async () => {
      for (const s of roots.value) await run('structure.remove', { structure: s.id });
      expect(roots.value).toEqual([]);
    };
    const load = () => run('data.load-url', { url: Crn, format: 'mmcif' });
    const view = () => {
      const { target: t, radius } = canvas.camera.getSettledSnapshot();
      return [...t, radius].map((x) => Math.round(x * 10) / 10);
    };
    await clear();
    await load();
    const framed = view();
    expect(framed[3]).toBeGreaterThan(5);

    await clear();
    await load();
    expect(view()).toEqual(framed);

    // a person's turn, a pan and a zoom with it
    const s = canvas.camera.getSettledSnapshot();
    canvas.camera.setState({ target: s.target.map((x) => x + 7) as never, radius: s.radius / 2 }, 0);
    canvas.camera.placed();
    expect(view()).not.toEqual(framed);
    await clear();
    await load();
    expect(view()).toEqual(framed);
  });

  describe('a load beside what the camera is on', () => {
    const Cbs = 'https://files.test/1cbs_updated.cif';
    const Tup = 'https://files.test/1tup.bcif';
    const Person = { origin: 'person' };
    type Loaded = { ok: boolean; message?: string; value?: { outOfView?: true } };
    const canvas = () => p.host.engine.canvas3d!;
    const rest = async () => {
      await p.settle();
      canvas().commit(true);
      canvas().camera.transition.complete();
      await p.settle();
    };
    const run = async (id: string, args: object = {}, options: object = {}) => {
      const r = (await p.commands.run(id as 'history.undo', args as never, options as never)) as Loaded;
      if (!r.ok) throw new Error(`${id}: ${r.message}`);
      await rest();
      return r;
    };
    const load = (url: string, options: object = {}, args: object = {}) =>
      run('data.load-url', { url, format: 'mmcif', ...args }, options);
    const view = () => {
      const { position, target: t } = canvas().camera.getSettledSnapshot();
      return [...position, ...t].map((x) => Math.round(x * 10) / 10);
    };
    const turn = () => {
      const s = canvas().camera.getSettledSnapshot();
      canvas().camera.setState({ position: s.position.map((x, i) => x + 3 * i) as never }, 0);
      canvas().camera.placed();
      expect(canvas().isCameraPlaced).toBe(true);
    };
    /** Whether the frame holds the whole scene */
    const isAllShown = () => {
      const { center, radius } = canvas().boundingSphereVisible;
      return isInFrame(canvas().camera.getSettledSnapshot(), 1, { center, radius } as never);
    };
    beforeEach(async () => {
      canvas().setAttribs({ keepPlacedCamera: true });
      for (const s of p.models.scene.roots.value) await run('structure.remove', { structure: s.id });
      await load(Cbs);
      expect(isAllShown()).toBe(true);
    });

    it('a person’s out of view is shown, in view it stays', async () => {
      turn();
      const from = view();
      expect((await load(Cbs, Person, { copy: true })).message).not.toContain('out of view');
      expect(view()).toEqual(from);
      const r = await load(Tup, Person);
      expect([r.message, r.value?.outOfView]).toEqual(['Loaded 1tup.bcif', undefined]);
      expect(view()).not.toEqual(from);
      expect([isAllShown(), canvas().isCameraPlaced]).toEqual([true, false]);
    });

    it('a script’s, a page’s and one the person moved on from leave it, and say so', async () => {
      turn();
      const from = view();
      for (const who of [{ origin: 'script' }, {}]) {
        const r = await load(Tup, who, { copy: true });
        expect([r.message, r.value?.outOfView]).toEqual(['Loaded 1tup.bcif; out of view', true]);
        expect(view()).toEqual(from);
      }
      const later = p.commands.run('data.load-url' as never, { url: Tup, copy: true } as never, Person as never);
      turn();
      const moved = view();
      expect(((await later) as Loaded).message).toBe('Loaded 1tup.bcif; out of view');
      await rest();
      expect(view()).toEqual(moved);
    });

    it('where nobody placed it, whoever loads: framed, nothing said; so after a focus and its way back', async () => {
      await run('focus.set', { target: { chain: 'A', residue: 45 } }, Person);
      expect(canvas().isCameraPlaced).toBe(true);
      await run('focus.clear', {}, Person);
      expect(canvas().isCameraPlaced).toBe(false);
      expect((await load(Tup)).message).toBe('Loaded 1tup.bcif');
      expect(isAllShown()).toBe(true);
    });

    it('a look, a session kept and opened again, a saved view: the camera is where it was put', async () => {
      turn();
      const from = view();
      for (const preset of ['polymer-cartoon', 'polymer-and-ligand'])
        await run('structure.apply-preset', { preset }, Person);
      expect(view()).toEqual(from);

      await run('camera.save-view', { name: 'mine' });
      const { bytes } = (await run('session.save', { form: 'archive' })).value as unknown as { bytes: Uint8Array };
      await run('camera.reset');
      await run('session.open', { data: bytes });
      expect(view()).toEqual(from);
      await load(Tup);
      expect(view()).toEqual(from);

      await run('camera.reset');
      const saved = p.models.savedViews.value.find((v) => v.name === 'mine')!;
      await run('camera.set', { camera: saved.camera });
      expect(view()).toEqual(from);
      await load(Tup, {}, { copy: true });
      expect(view()).toEqual(from);
    });

    it('what comes deeper than the camera saw is drawn; behind a clipping of somebody’s own it is out of view', async () => {
      const isCut = () => {
        const { near, far } = Camera.getClipDistances(canvas().camera.getSettledSnapshot());
        const { center, radius } = canvas().boundingSphereVisible;
        const depth = Vec3.distance(canvas().camera.state.position, center as Vec3);
        return depth - radius < near - 1 || depth + radius > far + 1;
      };
      const wheelOut = () => {
        const { position, target: t } = canvas().camera.getSettledSnapshot();
        canvas().camera.setState({ position: position.map((x, i) => t[i] + 4 * (x - t[i])) as never }, 0);
        canvas().camera.placed();
      };
      wheelOut();
      const from = view();
      expect((await load(Tup)).message).toBe('Loaded 1tup.bcif');
      expect([view(), isCut()]).toEqual([from, false]);
      await run('history.undo');
      const { cameraClipping } = canvas().props;
      canvas().setProps({ cameraClipping: { ...cameraClipping, radius: 70 } });
      expect((await load(Tup)).message).toBe('Loaded 1tup.bcif; out of view');
      canvas().setProps({ cameraClipping: { ...cameraClipping, radius: 0 } });
    });

    it('Undo and Redo of a load that moved it take it back and there, unless it was moved since', async () => {
      const history = async (id: string) => {
        await run(id);
        return view();
      };
      // the canvas's own frame, then a person's load over a turned view
      const fitted = view();
      await load(Tup);
      const both = view();
      expect(both).not.toEqual(fitted);
      expect(await history('history.undo')).toEqual(fitted);
      expect(canvas().isCameraPlaced).toBe(false);
      expect(await history('history.redo')).toEqual(both);
      await history('history.undo');

      turn();
      const turned = view();
      await load(Tup, Person);
      const shown = view();
      expect(shown).not.toEqual(turned);
      expect(await history('history.undo')).toEqual(turned);
      expect(canvas().isCameraPlaced).toBe(true);
      expect(await history('history.redo')).toEqual(shown);

      turn();
      const later = view();
      expect(await history('history.undo')).toEqual(later);
      expect(await history('history.redo')).toEqual(later);
      // a reset of the person's own is no load's
      await history('history.undo');
      await load(Tup);
      const reset = await history('camera.reset');
      expect(await history('history.undo')).toEqual(reset);
    });

    it('a session kept and opened as Reload does: a camera nobody touched is the canvas’s still', async () => {
      const fitted = view();
      for (const isPlaced of [false, true]) {
        if (isPlaced) turn();
        const { bytes } = (await run('session.save', { form: 'tree' })).value as unknown as { bytes: Uint8Array };
        const from = view();
        await run('session.open', { data: bytes });
        expect([view(), canvas().isCameraPlaced]).toEqual([from, isPlaced]);
        if (!isPlaced) expect(from).toEqual(fitted);
      }
    });

    it('a trajectory’s frames leave it', async () => {
      const dir = new URL('../../../../../../../data/examples/trajectory/', import.meta.url);
      const files = ['protein.pdb', 'protein.dcd'].map((name) => ({
        name,
        bytes: new Uint8Array(readFileSync(new URL(name, dir))),
      }));
      for (const s of p.models.scene.roots.value) await run('structure.remove', { structure: s.id });
      await run('data.load-trajectory', { model: { file: files[0] }, coordinates: { file: files[1] } }, Person);
      expect(isAllShown()).toBe(true);
      turn();
      const from = view();
      const [s] = p.models.scene.roots.value;
      for (const model of [2, 5, 9]) await run('structure.set-model', { structure: s.id, model }, Person);
      expect(view()).toEqual(from);
    });
  });
});
