/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { Asset, DefaultAssetManager } from '@molstar/core/util/assets';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { forEachTexel } from '@molstar/graphics/gl/renderer/environment-light';
import { createContext } from '@molstar/graphics/gl/webgl/context';
import { createHdr, createHdrPanorama } from '@molstar/test-harness/hdr';
import { createGl } from '../../../gl/_test/gl.shim.js';
import { finish } from '../../../gl/_test/slices.js';
import { Camera } from '../../camera.js';
import { type ImageFile, readImageFile } from '../../image-file.js';
import { BackgroundParams, BackgroundPass, type BackgroundProps } from '../background.js';
import type { PostprocessingProps } from '../postprocessing.js';
import { createPanoramaFaces } from '../panorama.js';

const read = (bytes: Uint8Array) => readImageFile(bytes, 'the test');
const encode = (v: number) => 255 * (v <= 0.0031308 ? 12.92 * v : 1.055 * v ** (1 / 2.4) - 0.055);

/** A picture for screens of the colors `getColor` has */
function createPicture(width: number, height: number, getColor: (x: number, y: number) => number): ImageFile {
  const data = new Uint8Array(width * height * 4).fill(255);
  for (let i = 0; i < width * height; ++i) data.fill(getColor(i % width, Math.floor(i / width)), i * 4, i * 4 + 3);
  return { width, height, data };
}

// graphics spec, environment.md §4
describe('a panorama as the faces of a skybox', () => {
  it('has the colors where the light of the panorama comes from', async () => {
    const getLight = (x: number, y: number, z: number) => [0.5 + 0.4 * x, 0.5 + 0.4 * y, 0.5 + 0.4 * z] as const;
    const faces = finish(createPanoramaFaces(await read(createHdrPanorama(256, getLight))));
    const size = Math.sqrt(faces.length / 24);
    expect(size).toBe(Math.round(256 / Math.PI));
    let most = 0;
    forEachTexel(size, (x, y, z, i) => {
      getLight(x, y, z).forEach((v, c) => (most = Math.max(most, Math.abs(faces[i * 4 + c] - encode(v)))));
      if (faces[i * 4 + 3] !== 255) most = Infinity;
    });
    // 1.3 of 255; 154 with its sides swapped
    expect(most).toBeLessThan(4);
  });

  it('shows what is brighter than white as white', async () => {
    const faces = finish(createPanoramaFaces(await read(createHdr(8, 4, () => [0, 0.5, 40]))));
    expect(Array.from(faces.subarray(0, 4))).toEqual([0, 188, 255, 255]);
  });

  it('goes on where the sides of the picture meet', () => {
    // right behind, as much of the last column as of the first (a face of 21 texels has some in its middle)
    const faces = finish(createPanoramaFaces(createPicture(66, 33, (x) => (x === 0 ? 200 : x === 65 ? 100 : 0))));
    const size = Math.sqrt(faces.length / 24);
    const behind: number[] = [];
    forEachTexel(size, (x, y, z, i) => {
      if (z > 0.7 && Math.abs(x) < 0.001) behind.push(faces[i * 4]);
    });
    expect(behind).toEqual(Array(21).fill(150));
  });

  it('is of 2048 texels a side at most, each of all that is there', { tags: ['medium'] }, () => {
    const faces = finish(createPanoramaFaces(createPicture(16384, 4, (x) => (x % 2) * 255)));
    expect(faces.length).toBe(2048 * 2048 * 24);
    // (black and white in turns: neither is left)
    for (let i = 0; i < faces.length; i += 4 * 1013) expect(faces[i]).toBe(128);
  });
});

describe('the panorama behind the scene', () => {
  const file = (name: string, bytes: Uint8Array) => Asset.File(new File([bytes as Uint8Array<ArrayBuffer>], name));
  const createFile = (name: string) =>
    file(
      name,
      createHdrPanorama(16, () => [1, 1, 1]),
    );
  const defaults = PD.getDefaultValues((BackgroundParams.variant.map('panorama') as PD.Group<any>).params);
  const panorama = (source: Asset.File, params = {}): BackgroundProps => ({
    variant: {
      name: 'panorama',
      params: { ...defaults, source: { name: 'file', params: source }, ...params },
    } as never,
  });
  const Off: BackgroundProps = { variant: { name: 'off', params: {} } };

  function createPass() {
    const graphics = createContext(createGl(32, 32, {}));
    const manager = new DefaultAssetManager();
    const pass = new BackgroundPass(graphics, manager, 32, 32);
    const camera = new Camera({ position: Vec3.create(0, 0, 50) });
    camera.update();
    const make = vi.spyOn(graphics.resources, 'cubeLevelsTexture');
    const loaded: boolean[] = [];
    return {
      manager,
      pending: graphics.resources.pending,
      make,
      loaded,
      show: (props: BackgroundProps) => pass.update(camera, props, (changed) => changed && loaded.push(changed)),
      isShown: (background: BackgroundProps) =>
        pass.isEnabled({ enabled: true, background } as unknown as PostprocessingProps),
      dispose: () => pass.dispose(),
    };
  }

  it('is shown once it is loaded: pending work that no frame waits for', async () => {
    const { manager, pending, make, loaded, show, isShown } = createPass();
    const a = createFile('a.hdr');
    show(panorama(a));
    await pending.whenSettled();
    expect(pending.isReady()).toBe(false);
    expect(isShown(panorama(a))).toBe(false);
    await pending.whenReady();
    expect(isShown(panorama(a))).toBe(true);
    expect(loaded).toEqual([true]);
    // held as long as it is shown, for a session that is exported
    expect(manager.has(a)).toBe(true);

    // turned, not read again
    show(panorama(a, { rotation: { x: 0, y: 90, z: 0 } }));
    expect(pending.isReady()).toBe(true);
    expect(make).toHaveBeenCalledTimes(1);

    const destroy = vi.spyOn(make.mock.results[0].value, 'destroy');
    show(Off);
    expect(destroy).toHaveBeenCalled();
    expect(isShown(Off)).toBe(false);
    expect(manager.has(a)).toBe(false);
  });

  it('is forgotten where another is asked for while it loads, or the canvas is gone', async () => {
    const { manager, pending, make, loaded, show, dispose } = createPass();
    const error = vi.spyOn(console, 'error').mockImplementation(() => {});
    const [text, a, b] = [file('notes.txt', new Uint8Array(8)), createFile('a.hdr'), createFile('b.hdr')];
    show(panorama(text));
    show(panorama(a));
    await pending.whenReady();
    expect(error).not.toHaveBeenCalled();
    expect(loaded).toEqual([true]);
    show(panorama(b));
    dispose();
    await pending.whenReady();
    expect(make).toHaveBeenCalledTimes(1);
    expect([text, a, b].map((f) => manager.has(f))).toEqual([false, false, false]);
  });

  it('says why it is not read, once', async () => {
    const { manager, pending, make, show, isShown } = createPass();
    const error = vi.spyOn(console, 'error').mockImplementation(() => {});
    const text = file('notes.txt', new Uint8Array(8));
    show(panorama(text));
    await pending.whenReady();
    show(panorama(text));
    expect(pending.isReady()).toBe(true);
    expect(error).toHaveBeenCalledTimes(1);
    expect(String(error.mock.lastCall![1])).toContain('the panorama is not an image that is read');
    expect(isShown(panorama(text))).toBe(false);
    show(Off);
    expect(make).not.toHaveBeenCalled();
    expect(manager.has(text)).toBe(false);
  });
});
