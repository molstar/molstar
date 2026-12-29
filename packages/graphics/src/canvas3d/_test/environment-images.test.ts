/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { beforeEach, describe, expect, it, vi } from 'vitest';
import { Asset, DefaultAssetManager } from '@molstar/core/util/assets';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { createPendingWork } from '@molstar/graphics/gl/pending-work';
import { RendererParams, type RendererProps } from '@molstar/graphics/gl/renderer';
import type { EnvironmentImage } from '@molstar/graphics/gl/renderer/environment-image';
import { createHdr, createHdrPanorama } from '@molstar/test-harness/hdr';
import { EnvironmentImages } from '../environment-images.js';
import { BackgroundParams, type BackgroundProps } from '../passes/background.js';

type Props = RendererProps['environment'];

const Environment = RendererParams.environment;
const getDefaults = (name: string) => PD.getDefaultValues((Environment.map(name) as PD.Group<any>).params);
const Studio = { name: 'studio', params: getDefaults('studio') } as Props;
const Skybox = { name: 'skybox', params: getDefaults('skybox') } as Props;
const file = (name: string, bytes: Uint8Array) => Asset.File(new File([bytes as Uint8Array<ArrayBuffer>], name));
const image = (source: Asset.File) =>
  ({ name: 'image', params: { ...getDefaults('image'), source: { name: 'file', params: source } } }) as Props;

const NoBackground: BackgroundProps = { variant: { name: 'off', params: {} } };
function skybox(faces: Asset.File[], rotation = { x: 0, y: 0, z: 0 }): BackgroundProps {
  const params = PD.getDefaultValues((BackgroundParams.variant.map('skybox') as PD.Group<any>).params);
  const [px, nx, py, ny, pz, nz] = faces;
  return {
    variant: {
      name: 'skybox',
      params: { ...params, rotation, faces: { name: 'files', params: { px, nx, py, ny, pz, nz } } },
    } as BackgroundProps['variant'],
  };
}
function panorama(source: Asset.File, rotation = { x: 0, y: 0, z: 0 }): BackgroundProps {
  const params = PD.getDefaultValues((BackgroundParams.variant.map('panorama') as PD.Group<any>).params);
  return {
    variant: {
      name: 'panorama',
      params: { ...params, rotation, source: { name: 'file', params: source } },
    } as BackgroundProps['variant'],
  };
}

const White = file(
  'white.hdr',
  createHdrPanorama(16, () => [1, 1, 1]),
);
/** light from above */
const Above = file(
  'above.hdr',
  createHdrPanorama(16, (_x, y) => (y > 0 ? [2, 2, 2] : [1, 1, 1])),
);
const Broken = file('broken.hdr', new TextEncoder().encode('#?RADIANCE\n\n-Y 2 +X 4\n'));
/** a line of black, 4 bytes for each of its pixels as it is wider than any that is encoded */
const Wide = file(
  'wide.hdr',
  Uint8Array.from([...new TextEncoder().encode('#?RADIANCE\n\n-Y 1 +X 40000\n'), ...new Uint8Array(160000)]),
);
const Text = file('notes.txt', new TextEncoder().encode('no image'));

const createGraphics = () => ({ resources: { pending: createPendingWork() } }) as unknown as GraphicsContext;

describe('images of the environment light', () => {
  let manager: DefaultAssetManager;
  let graphics: GraphicsContext;
  let given: (EnvironmentImage | undefined)[];
  let images: EnvironmentImages;
  const ready = () => graphics.resources.pending.whenReady();
  /** how much more light from above than from below the last one given has */
  const fromAbove = () => given.at(-1)!.light.diffuse[3];

  beforeEach(() => {
    manager = new DefaultAssetManager();
    graphics = createGraphics();
    given = [];
    images = new EnvironmentImages(graphics, manager, (i) => given.push(i));
  });

  it('gives the light of a file once it is loaded, pending work meanwhile, and none when it is left', async () => {
    images.update(image(Above), NoBackground);
    // (no frame waits for it)
    await graphics.resources.pending.whenSettled();
    expect(graphics.resources.pending.isReady()).toBe(false);
    expect(given).toEqual([]);
    await ready();
    expect(given.length).toBe(1);
    expect(fromAbove()).toBeGreaterThan(0.2);
    // held as long as it is shown, for a session that is exported
    expect(manager.has(Above)).toBe(true);

    // other settings of it load nothing
    images.update(image(Above), NoBackground);
    expect(graphics.resources.pending.isReady()).toBe(true);
    expect(given.length).toBe(1);

    images.update(Studio, NoBackground);
    expect(given.slice(1)).toEqual([undefined]);
    expect(manager.has(Above)).toBe(false);
  });

  it('loads nothing without an image: a room, no file yet, no skybox shown', () => {
    images.update(undefined, undefined);
    images.update(Studio, NoBackground);
    images.update({ name: 'image', params: getDefaults('image') } as Props, NoBackground);
    images.update(Skybox, NoBackground);
    expect(graphics.resources.pending.trackedCount).toBe(0);
    expect(given).toEqual([]);
  });

  it('has the light of the skybox that is shown, turned as it is', async () => {
    // the top alone, one of a color to tell
    const faces = Array.from({ length: 6 }, (_, i) =>
      file(
        `${i}.hdr`,
        createHdr(4, 4, () => (i === 2 ? [6, 3, 3] : [0, 0, 0])),
      ),
    );
    images.update(Skybox, skybox(faces));
    await ready();
    expect(fromAbove()).toBeGreaterThan(1);
    expect(given[0]!.light.diffuse[0]).toBeGreaterThan(given[0]!.light.diffuse[1] * 1.9);
    expect(given[0]!.rotation).toEqual({ x: 0, y: 0, z: 0 });

    // turned, not read again
    images.update(Skybox, skybox(faces, { x: 90, y: 0, z: 0 }));
    expect(graphics.resources.pending.isReady()).toBe(true);
    expect(given.length).toBe(2);
    expect(given[1]!.rotation).toEqual({ x: 90, y: 0, z: 0 });
    expect(given[1]!.light).toBe(given[0]!.light);

    images.update(Skybox, NoBackground);
    expect(given.at(-1)).toBeUndefined();
    for (const f of faces) expect(manager.has(f)).toBe(false);
  });

  it('has the light of the panorama that is shown, turned as it is', async () => {
    images.update(Skybox, panorama(Above));
    await ready();
    expect(fromAbove()).toBeGreaterThan(0.2);
    images.update(Skybox, panorama(Above, { x: 0, y: 90, z: 0 }));
    expect(graphics.resources.pending.isReady()).toBe(true);
    expect(given.length).toBe(2);
    expect(given[1]).toEqual({ light: given[0]!.light, rotation: { x: 0, y: 90, z: 0 } });
    images.update(Skybox, NoBackground);
    expect(given.at(-1)).toBeUndefined();
    expect(manager.has(Above)).toBe(false);
  });

  it('keeps an image until the next is loaded, and forgets one replaced while it loads', async () => {
    images.update(image(White), NoBackground);
    await ready();
    expect(Math.abs(fromAbove())).toBeLessThan(0.01);
    images.update(image(Text), NoBackground);
    images.update(image(Above), NoBackground);
    expect(given.length).toBe(1);
    // (what was replaced fails unheard: it is no image)
    const error = vi.spyOn(console, 'error').mockImplementation(() => {});
    await ready();
    expect(error).not.toHaveBeenCalled();
    expect(given.length).toBe(2);
    expect(fromAbove()).toBeGreaterThan(0.2);
    expect([White, Text, Above].map((a) => manager.has(a))).toEqual([false, false, true]);
  });

  it('says why an image is not read, and leaves the light even', async () => {
    const error = vi.spyOn(console, 'error').mockImplementation(() => {});
    images.update(image(White), NoBackground);
    await ready();
    const reasons = [];
    for (const broken of [Broken, Text, Wide]) {
      images.update(image(broken), NoBackground);
      await ready();
      expect(given.at(-1)).toBeUndefined();
      reasons.push(String(error.mock.lastCall![1]));
      // not tried again until another is asked for
      images.update(image(broken), NoBackground);
      expect(graphics.resources.pending.isReady()).toBe(true);
    }
    expect(reasons[0]).toContain('it ends before its last line');
    expect(reasons[1]).toContain('not an image that is read');
    expect(reasons[2]).toContain('it is 40000 × 1 pixels, more than 16384 a side');
  });

  it('gives its light again to a renderer made on another context, loaded before or meanwhile', async () => {
    images.update(image(Above), NoBackground);
    const next = createGraphics();
    images.setContext(next);
    expect(next.resources.pending.isReady()).toBe(false);
    await next.resources.pending.whenReady();
    expect(given.length).toBe(1);
    images.setContext(createGraphics());
    expect(given.length).toBe(2);
    expect(given[1]).toEqual(given[0]);
  });

  it('gives nothing once disposed', async () => {
    images.update(image(Above), NoBackground);
    images.dispose();
    await ready();
    expect(given).toEqual([]);
    expect(manager.has(Above)).toBe(false);
  });
});
