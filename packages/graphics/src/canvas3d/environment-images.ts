/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { Asset, AssetManager } from '@molstar/core/util/assets';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { RendererProps } from '@molstar/graphics/gl/renderer';
import {
  averageImage,
  createPanoramaLight,
  createSkyboxLight,
  type EnvironmentImage,
  fromDecodedImage,
  fromHdrFile,
  type LightImage,
  PanoramaSize,
  type Pixels,
  SkyboxFaceSize,
} from '@molstar/graphics/gl/renderer/environment-image';
import { finishBetweenFrames, type Slices } from '@molstar/graphics/gl/renderer/environment-light';
import { type ImageFile, readImageFile } from './image-file.js';
import {
  type BackgroundProps,
  getAroundAssets,
  getAroundHash,
  getImageAsset,
  getImageHash,
} from './passes/background.js';

type Rotation = EnvironmentImage['rotation'];

interface Source {
  readonly key: string;
  /** a picture of all directions, or six faces: +x, -x, +y, -y, +z, -z */
  readonly getAssets: (manager: AssetManager) => Asset[];
  readonly rotation?: Rotation;
}

interface Entry {
  readonly key: string;
  rotation: Rotation;
  /** what is read, held as the background's images are: an exported session has them */
  readonly held: Asset.Wrapper<'binary'>[];
  loading?: Promise<void>;
  light?: EnvironmentImage['light'];
  /** another image, or none, took its place */
  isDropped: boolean;
}

function getSource(
  environment: RendererProps['environment'] | undefined,
  background: BackgroundProps | undefined,
): Source | undefined {
  if (environment?.name === 'image') {
    const { source } = environment.params;
    if (!source.params) return undefined;
    return { key: getImageHash(source), getAssets: (manager) => [getImageAsset(manager, source)] };
  }
  const variant = environment?.name === 'skybox' ? background?.variant : undefined;
  if (variant?.name !== 'skybox' && variant?.name !== 'panorama') return undefined;
  const key = getAroundHash(variant);
  if (!key) return undefined;
  return { key, getAssets: (manager) => getAroundAssets(manager, variant), rotation: variant.params.rotation };
}

const toLight = (image: ImageFile): LightImage => ('data' in image ? fromDecodedImage(image) : fromHdrFile(image));

/**
 * The images that a canvas is lit with (`RendererProps.environment`: the skybox or panorama shown, a file;
 * `_spec/environment.md §4`): read, filtered in slices between frames, then given to `onChange` with how they are
 * turned, for the renderer (`Renderer.setEnvironmentImage`). Pending work of the context meanwhile, so that images wait
 * for it, but no frame: until then the light is even
 */
export class EnvironmentImages {
  private entry: Entry | undefined;

  constructor(
    private graphics: GraphicsContext,
    private readonly assetManager: AssetManager,
    private readonly onChange: (image: EnvironmentImage | undefined) => void,
  ) {}

  /** To what the props say. An image shown stays until the next is loaded */
  update(environment: RendererProps['environment'] | undefined, background: BackgroundProps | undefined) {
    const source = getSource(environment, background);
    const { entry } = this;
    if (entry && entry.key === source?.key) {
      const { rotation: a } = entry;
      const { rotation: b } = source;
      entry.rotation = b;
      if (entry.light && (a?.x !== b?.x || a?.y !== b?.y || a?.z !== b?.z)) this.emit();
      return;
    }
    if (entry) this.drop(entry);
    this.entry = undefined;
    if (!source) {
      if (entry) this.onChange(undefined);
      return;
    }
    const next: Entry = { key: source.key, rotation: source.rotation, held: [], isDropped: false };
    this.entry = next;
    next.loading = this.load(next, source.getAssets(this.assetManager));
    this.track(next.loading);
  }

  /** After the renderer was made again on another context */
  setContext(graphics: GraphicsContext) {
    this.graphics = graphics;
    if (this.entry?.light) this.emit();
    else if (this.entry?.loading) this.track(this.entry.loading);
  }

  dispose() {
    if (this.entry) this.drop(this.entry);
    this.entry = undefined;
  }

  private emit() {
    const { light, rotation } = this.entry!;
    this.onChange(light && { light, rotation });
  }

  private track(loading: Promise<void>) {
    this.graphics.resources.pending.track(loading, 'environment light', { holdsFrames: false });
  }

  private drop(entry: Entry) {
    entry.isDropped = true;
    for (const asset of entry.held) asset.dispose();
    entry.held.length = 0;
  }

  private async load(entry: Entry, assets: readonly Asset[]) {
    try {
      const light = await this.createLight(entry, assets);
      if (!light) return;
      entry.light = light;
      this.emit();
    } catch (e) {
      // (what is no longer asked for may fail unheard)
      if (entry.isDropped) return;
      this.onChange(undefined);
      throw e;
    } finally {
      entry.loading = undefined;
    }
  }

  /** The light of `assets`; none where they were dropped meanwhile */
  private async createLight(entry: Entry, assets: readonly Asset[]) {
    const files = await Promise.all(assets.map((asset) => this.read(entry, asset)));
    const isPanorama = files.length === 1;
    const [width, height] = isPanorama ? PanoramaSize : [SkyboxFaceSize, SkyboxFaceSize];
    const images: Pixels[] = [];
    const finish = <T>(work: Slices<T>) => finishBetweenFrames(work, () => entry.isDropped);
    for (const file of files) {
      if (entry.isDropped) return undefined;
      // one after the other: decoded, an image takes many times the memory
      const image = toLight(await readImageFile(file, isPanorama ? 'the image' : 'a face of the skybox'));
      const small = await finish(averageImage(image, width, height));
      if (!small) return undefined;
      images.push(small);
    }
    return finish(isPanorama ? createPanoramaLight(images[0]) : createSkyboxLight(images));
  }

  private async read(entry: Entry, asset: Asset) {
    const wrapper = await this.assetManager.resolve(asset, 'binary', { shared: true }).run();
    if (entry.isDropped) wrapper.dispose();
    else entry.held.push(wrapper);
    return wrapper.data;
  }
}
