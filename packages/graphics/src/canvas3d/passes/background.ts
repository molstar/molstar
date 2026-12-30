/**
 * Copyright (c) 2022-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { PassBuilder } from './pass-builder.js';
import { QuadPositions } from '@molstar/graphics/gl/compute/util';
import { type ComputeRenderable, createComputeRenderable } from '@molstar/graphics/gl/renderable';
import {
  AttributeSpec,
  DefineSpec,
  TextureSpec,
  UniformSpec,
  type Values,
  ValueSpec,
} from '@molstar/graphics/gl/renderable/schema';
import { ShaderCode } from '@molstar/graphics/gl/shader-code';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { RenderState } from '@molstar/graphics/gl/render-state';
import { createNullTexture, type CubeFaces, type Texture } from '@molstar/graphics/gl/texture';
import { Mat4 } from '@molstar/core/math/linear-algebra/3d/mat4';
import { ValueCell } from '@molstar/core/util/value-cell';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Camera, type ICamera } from '../camera.js';
import { Viewport } from '../camera/util.js';
import { readImageFile } from '../image-file.js';
import { createPanoramaFaces } from './panorama.js';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { Vec2 } from '@molstar/core/math/linear-algebra/3d/vec2';
import { Color } from '@molstar/core/util/color';
import { type ColorSpace, colorToVec3, PanoramaSourceParam } from '@molstar/graphics/gl/renderer';
import { finishBetweenFrames } from '@molstar/graphics/gl/renderer/environment-light';
import { Asset, type AssetManager } from '@molstar/core/util/assets';
import { Vec4 } from '@molstar/core/math/linear-algebra/3d/vec4';
import { degToRad } from '@molstar/core/math/misc';
import { Mat3 } from '@molstar/core/math/linear-algebra/3d/mat3';
import { Euler } from '@molstar/core/math/linear-algebra/3d/euler';
import type { PostprocessingProps } from './postprocessing.js';

const SharedParams = {
  opacity: PD.Numeric(1, { min: 0.0, max: 1.0, step: 0.01 }),
  saturation: PD.Numeric(0, { min: -1, max: 1, step: 0.01 }),
  lightness: PD.Numeric(0, { min: -1, max: 1, step: 0.01 }),
};

/** Of what is all around the scene */
const AroundParams = {
  blur: PD.Numeric(
    0,
    { min: 0.0, max: 1.0, step: 0.01 },
    { description: 'Note, this only works in WebGL2 or when "EXT_shader_texture_lod" is available.' },
  ),
  rotation: PD.Group({
    x: PD.Numeric(0, { min: 0, max: 360, step: 1 }, { immediateUpdate: true }),
    y: PD.Numeric(0, { min: 0, max: 360, step: 1 }, { immediateUpdate: true }),
    z: PD.Numeric(0, { min: 0, max: 360, step: 1 }, { immediateUpdate: true }),
  }),
  ...SharedParams,
};

const SkyboxParams = {
  faces: PD.MappedStatic('urls', {
    urls: PD.Group(
      {
        nx: PD.Text('', { label: 'Negative X / Left' }),
        ny: PD.Text('', { label: 'Negative Y / Bottom' }),
        nz: PD.Text('', { label: 'Negative Z / Back' }),
        px: PD.Text('', { label: 'Positive X / Right' }),
        py: PD.Text('', { label: 'Positive Y / Top' }),
        pz: PD.Text('', { label: 'Positive Z / Front' }),
      },
      { isExpanded: true, label: 'URLs' },
    ),
    files: PD.Group(
      {
        nx: PD.File({ label: 'Negative X / Left', accept: 'image/*' }),
        ny: PD.File({ label: 'Negative Y / Bottom', accept: 'image/*' }),
        nz: PD.File({ label: 'Negative Z / Back', accept: 'image/*' }),
        px: PD.File({ label: 'Positive X / Right', accept: 'image/*' }),
        py: PD.File({ label: 'Positive Y / Top', accept: 'image/*' }),
        pz: PD.File({ label: 'Positive Z / Front', accept: 'image/*' }),
      },
      { isExpanded: true, label: 'Files' },
    ),
  }),
  ...AroundParams,
};
type SkyboxProps = PD.Values<typeof SkyboxParams>;

const PanoramaParams = { source: PanoramaSourceParam, ...AroundParams };

const ImageParams = {
  source: PD.MappedStatic('url', {
    url: PD.Text(''),
    file: PD.File({ accept: 'image/*' }),
  }),
  blur: PD.Numeric(
    0,
    { min: 0.0, max: 1.0, step: 0.01 },
    {
      description:
        'Note, this only works in WebGL2 or with power-of-two images and when "EXT_shader_texture_lod" is available.',
    },
  ),
  ...SharedParams,
  coverage: PD.Select('viewport', PD.arrayToOptions(['viewport', 'canvas'])),
};
type ImageProps = PD.Values<typeof ImageParams>;

const HorizontalGradientParams = {
  topColor: PD.Color(Color(0xdddddd)),
  bottomColor: PD.Color(Color(0xeeeeee)),
  ratio: PD.Numeric(0.5, { min: 0.0, max: 1.0, step: 0.01 }),
  coverage: PD.Select('viewport', PD.arrayToOptions(['viewport', 'canvas'])),
};

const RadialGradientParams = {
  centerColor: PD.Color(Color(0xdddddd)),
  edgeColor: PD.Color(Color(0xeeeeee)),
  ratio: PD.Numeric(0.5, { min: 0.0, max: 1.0, step: 0.01 }),
  coverage: PD.Select('viewport', PD.arrayToOptions(['viewport', 'canvas'])),
};

export const BackgroundParams = {
  variant: PD.MappedStatic(
    'off',
    {
      off: PD.EmptyGroup(),
      skybox: PD.Group(SkyboxParams, { isExpanded: true }),
      panorama: PD.Group(PanoramaParams, { isExpanded: true }),
      image: PD.Group(ImageParams, { isExpanded: true }),
      horizontalGradient: PD.Group(HorizontalGradientParams, { isExpanded: true }),
      radialGradient: PD.Group(RadialGradientParams, { isExpanded: true }),
    },
    { label: 'Environment' },
  ),
};
export type BackgroundProps = PD.Values<typeof BackgroundParams>;
export type AroundProps = Extract<BackgroundProps['variant'], { name: 'skybox' | 'panorama' }>;

/** What is shown all around, a skybox's images or a panorama made into one */
interface Skybox {
  readonly key: string;
  texture: Texture;
  readonly assets: Asset[];
  loaded: boolean;
}

export class BackgroundPass {
  private renderable: BackgroundRenderable;

  private skybox: Skybox | undefined;

  private image:
    | {
        texture: Texture;
        props: ImageProps;
        asset: Asset;
        loaded: boolean;
      }
    | undefined;

  private readonly camera = new Camera();
  private readonly target = Vec3();
  private readonly position = Vec3();
  private readonly dir = Vec3();

  constructor(
    private readonly graphics: GraphicsContext,
    private readonly assetManager: AssetManager,
    width: number,
    height: number,
  ) {
    this.renderable = getBackgroundRenderable(graphics, width, height);
    Vec2.set(this.targetSize, width, height);
  }

  /** the target's size; the frame's is the texture size where the camera is a tile of a larger frame (`update`) */
  private readonly targetSize = Vec2();
  private readonly frame = Viewport();

  setSize(width: number, height: number) {
    Vec2.set(this.targetSize, width, height);
    this.setTexSize(width, height);
  }

  private setTexSize(width: number, height: number) {
    const [w, h] = this.renderable.values.uTexSize.ref.value;
    if (width !== w || height !== h) {
      ValueCell.update(
        this.renderable.values.uTexSize,
        Vec2.set(this.renderable.values.uTexSize.ref.value, width, height),
      );
    }
  }

  private clearSkybox() {
    if (this.skybox !== undefined) {
      this.skybox.texture.destroy();
      this.skybox.assets.forEach((a) => this.assetManager.release(a));
      this.skybox = undefined;
    }
  }

  private loadSkybox(key: string, faces: SkyboxProps['faces'], onload?: (changed: boolean) => void) {
    // the load's own entry, not the current one: a load superseded meanwhile marks nothing (a callback before the
    // entry exists, an asset already loaded, is kept for it)
    let entry: Skybox | undefined;
    let loadedEarly: boolean | undefined;
    const { texture, assets } = getSkyboxTexture(this.graphics, this.assetManager, faces, (errored) => {
      if (entry) entry.loaded = !errored;
      else loadedEarly = !errored;
      onload?.(true);
    });
    entry = { key, texture, assets, loaded: loadedEarly ?? false };
    this.showSkybox(entry);
  }

  /** A panorama, as the skybox it is made into between frames: pending work, but no frame waits for it */
  private loadPanorama(key: string, source: ImageProps['source'], onload?: (changed: boolean) => void) {
    const asset = getImageAsset(this.assetManager, source);
    const entry: Skybox = { key, texture: createNullTexture(), assets: [], loaded: false };
    this.showSkybox(entry);
    const isDropped = () => this.skybox !== entry;
    const load = async () => {
      const file = await this.assetManager.resolve(asset, 'binary', { shared: true }).run();
      if (isDropped()) return file.dispose();
      entry.assets.push(asset);
      const image = await readImageFile(file.data, 'the panorama');
      const faces = await finishBetweenFrames(createPanoramaFaces(image), isDropped);
      if (!faces) return;
      entry.texture = this.graphics.resources.cubeLevelsTexture([faces]);
      entry.loaded = true;
      this.showSkybox(entry);
      onload?.(true);
    };
    const loading = load().catch((e) => {
      // (what is no longer asked for may fail unheard)
      if (!isDropped()) throw e;
    });
    this.graphics.resources.pending.track(loading, 'background panorama', { holdsFrames: false });
  }

  private showSkybox(entry: Skybox) {
    this.skybox = entry;
    ValueCell.update(this.renderable.values.tSkybox, entry.texture);
    this.renderable.update();
  }

  private updateSkybox(camera: ICamera, variant: AroundProps, onload?: (changed: boolean) => void) {
    const key = getAroundHash(variant);
    if (key === undefined) {
      this.clearSkybox();
      onload?.(false);
      return;
    }
    if (this.skybox?.key !== key) {
      this.clearSkybox();
      if (variant.name === 'skybox') this.loadSkybox(key, variant.params.faces, onload);
      else this.loadPanorama(key, variant.params.source, onload);
    } else {
      onload?.(false);
    }
    const props = variant.params;

    let cam = camera;
    if (camera.state.mode === 'orthographic') {
      this.camera.setState({ ...camera.state, mode: 'perspective' });
      // the viewport and a tile's crop of the camera's (its projection the frame's part: a tile of an image draws its
      // part of the frame's sky)
      Viewport.copy(this.camera.viewport, camera.viewport);
      if (camera.crop) Camera.copyCrop(this.camera.crop, camera.crop);
      else this.camera.crop.enabled = false;
      this.camera.update();
      cam = this.camera;
    }

    const m = this.renderable.values.uViewDirectionProjectionInverse.ref.value;
    if (Mat4.isZero(camera.headRotation)) {
      Vec3.sub(this.dir, cam.state.position, cam.state.target);
      Vec3.setMagnitude(this.dir, this.dir, 0.1);
      Vec3.copy(this.position, this.dir);
      Mat4.lookAt(m, this.position, this.target, cam.state.up);
    } else {
      Mat4.invert(m, camera.headRotation);
    }
    Mat4.mul(m, cam.projection, m);
    Mat4.invert(m, m);
    ValueCell.update(this.renderable.values.uViewDirectionProjectionInverse, m);

    const r = this.renderable.values.uRotation.ref.value;
    Mat3.fromEuler(
      r,
      Euler.create(degToRad(props.rotation.x), degToRad(props.rotation.y), degToRad(props.rotation.z)),
      'XYZ',
    );
    ValueCell.update(this.renderable.values.uRotation, r);

    ValueCell.updateIfChanged(this.renderable.values.uBlur, props.blur);
    ValueCell.updateIfChanged(this.renderable.values.uOpacity, props.opacity);
    ValueCell.updateIfChanged(this.renderable.values.uSaturation, props.saturation);
    ValueCell.updateIfChanged(this.renderable.values.uLightness, props.lightness);
    ValueCell.updateIfChanged(this.renderable.values.dVariant, 'skybox');
    this.renderable.update();
  }

  private clearImage() {
    if (this.image !== undefined) {
      this.image.texture.destroy();
      this.assetManager.release(this.image.asset);
      this.image = undefined;
    }
  }

  private updateImage(props: ImageProps, onload?: (loaded: boolean) => void) {
    if (!props.source.params) {
      this.clearImage();
      onload?.(false);
      return;
    }
    if (
      !this.image ||
      !this.image.props.source.params ||
      !areImageTexturePropsEqual(props.source, this.image.props.source)
    ) {
      this.clearImage();
      // as the skybox's: the load's own entry
      let entry: NonNullable<typeof this.image> | undefined;
      let loadedEarly: boolean | undefined;
      const { texture, asset } = getImageTexture(this.graphics, this.assetManager, props.source, (errored) => {
        if (entry) entry.loaded = !errored;
        else loadedEarly = !errored;
        onload?.(true);
      });
      entry = { texture, props: { ...props }, asset, loaded: loadedEarly ?? false };
      this.image = entry;
      ValueCell.update(this.renderable.values.tImage, texture);
      this.renderable.update();
    } else {
      onload?.(false);
    }
    if (!this.image) return;

    ValueCell.updateIfChanged(this.renderable.values.uBlur, props.blur);
    ValueCell.updateIfChanged(this.renderable.values.uOpacity, props.opacity);
    ValueCell.updateIfChanged(this.renderable.values.uSaturation, props.saturation);
    ValueCell.updateIfChanged(this.renderable.values.uLightness, props.lightness);
    ValueCell.updateIfChanged(this.renderable.values.uViewportAdjusted, props.coverage === 'viewport' ? true : false);
    ValueCell.updateIfChanged(this.renderable.values.dVariant, 'image');
    this.renderable.update();
  }

  private updateImageScaling() {
    const v = this.renderable.values;
    const [w, h] = v.uTexSize.ref.value;
    const iw = this.image?.texture.getWidth() || 0;
    const ih = this.image?.texture.getHeight() || 0;
    const r = w / h;
    const ir = iw / ih;
    // responsive scaling with offset
    if (r < ir) {
      ValueCell.update(v.uImageScale, Vec2.set(v.uImageScale.ref.value, (iw * h) / ih, h));
    } else {
      ValueCell.update(v.uImageScale, Vec2.set(v.uImageScale.ref.value, w, (ih * w) / iw));
    }
    const [rw, rh] = v.uImageScale.ref.value;
    const sr = rw / rh;
    if (sr > r) {
      ValueCell.update(v.uImageOffset, Vec2.set(v.uImageOffset.ref.value, (1 - r / sr) / 2, 0));
    } else {
      ValueCell.update(v.uImageOffset, Vec2.set(v.uImageOffset.ref.value, 0, (1 - sr / r) / 2));
    }
  }

  private updateGradient(
    colorA: Color,
    colorB: Color,
    ratio: number,
    variant: 'horizontalGradient' | 'radialGradient',
    viewportAdjusted: boolean,
  ) {
    ValueCell.update(
      this.renderable.values.uGradientColorA,
      Color.toVec3Normalized(this.renderable.values.uGradientColorA.ref.value, colorA),
    );
    ValueCell.update(
      this.renderable.values.uGradientColorB,
      Color.toVec3Normalized(this.renderable.values.uGradientColorB.ref.value, colorB),
    );
    ValueCell.updateIfChanged(this.renderable.values.uGradientRatio, ratio);
    ValueCell.updateIfChanged(this.renderable.values.uViewportAdjusted, viewportAdjusted);
    ValueCell.updateIfChanged(this.renderable.values.dVariant, variant);
    this.renderable.update();
  }

  update(camera: ICamera, props: BackgroundProps, onload?: (changed: boolean) => void) {
    if (props.variant.name === 'off') {
      this.clearSkybox();
      this.clearImage();
      onload?.(false);
      return;
    } else if (props.variant.name === 'skybox' || props.variant.name === 'panorama') {
      this.clearImage();
      this.updateSkybox(camera, props.variant, onload);
    } else if (props.variant.name === 'image') {
      this.clearSkybox();
      this.updateImage(props.variant.params, onload);
    } else if (props.variant.name === 'horizontalGradient') {
      this.clearSkybox();
      this.clearImage();
      this.updateGradient(
        props.variant.params.topColor,
        props.variant.params.bottomColor,
        props.variant.params.ratio,
        props.variant.name,
        props.variant.params.coverage === 'viewport' ? true : false,
      );
      onload?.(false);
    } else if (props.variant.name === 'radialGradient') {
      this.clearSkybox();
      this.clearImage();
      this.updateGradient(
        props.variant.params.centerColor,
        props.variant.params.edgeColor,
        props.variant.params.ratio,
        props.variant.name,
        props.variant.params.coverage === 'viewport' ? true : false,
      );
      onload?.(false);
    }

    // a tile of a larger frame (`Camera.Crop`, the image pass's tiles): gradients and images span the frame, so they
    // read the frame's rectangle in the tile's coordinates and its size, as if the frame were the viewport
    const cropped = !!camera.crop?.enabled;
    const { x, y, width, height } = cropped ? Camera.getFrame(this.frame, camera) : camera.viewport;
    ValueCell.update(
      this.renderable.values.uViewport,
      Vec4.set(this.renderable.values.uViewport.ref.value, x, y, width, height),
    );
    if (cropped) {
      this.setTexSize(width, height);
      ValueCell.updateIfChanged(this.renderable.values.uViewportAdjusted, true);
    } else {
      this.setTexSize(this.targetSize[0], this.targetSize[1]);
    }
  }

  private _isEnabled(props: BackgroundProps) {
    return !!(
      (this.skybox && this.skybox.loaded) ||
      (this.image && this.image.loaded) ||
      props.variant.name === 'horizontalGradient' ||
      props.variant.name === 'radialGradient'
    );
  }

  isEnabled(props: PostprocessingProps) {
    return props.enabled && this._isEnabled(props.background);
  }

  private isReady() {
    return !!(
      (this.skybox && this.skybox.loaded) ||
      (this.image && this.image.loaded) ||
      this.renderable.values.dVariant.ref.value === 'horizontalGradient' ||
      this.renderable.values.dVariant.ref.value === 'radialGradient'
    );
  }

  private readonly bgColor = Vec3();
  private colorSpace: ColorSpace = 'display';

  /** The space the background is drawn in (`RendererProps.colorSpace`): its colours decoded to linear light where linear */
  setColorSpace(colorSpace: ColorSpace) {
    this.colorSpace = colorSpace;
    ValueCell.updateIfChanged(this.renderable.values.uLinearColor, colorSpace === 'linear');
  }

  clear(props: BackgroundProps, transparentBackground: boolean, backgroundColor: Color) {
    if (this._isEnabled(props) && transparentBackground) {
      this.graphics.clear({ color: [0, 0, 0, 0] });
    } else {
      // without environment: clear to the opaque background color so a premultiplied scene
      // can composite over it (overwritten anyway when the scene is opaque)
      colorToVec3(this.bgColor, backgroundColor, this.colorSpace);
      this.graphics.clear({ color: [this.bgColor[0], this.bgColor[1], this.bgColor[2], 1] });
    }
  }

  render(b: PassBuilder, props: BackgroundProps) {
    if (!this._isEnabled(props) || !this.isReady()) return;

    if (this.renderable.values.dVariant.ref.value === 'image') {
      this.updateImageScaling();
    }

    b.quad(this.renderable, RenderState.Alpha);
  }

  /**
   * What `render` draws for `props`, without changing the background (prepare mode, with props that may never be set):
   * the program of the props' variant, no images loaded or freed
   */
  prepare(b: PassBuilder, props: BackgroundProps) {
    const { name } = props.variant;
    if (name === 'off') return;
    const variant = this.renderable.values.dVariant;
    const current = variant.ref.value;
    ValueCell.updateIfChanged(variant, name === 'panorama' ? 'skybox' : name);
    this.renderable.update();
    b.quad(this.renderable, RenderState.Alpha);
    ValueCell.updateIfChanged(variant, current);
    this.renderable.update();
  }

  dispose() {
    this.clearSkybox();
    this.clearImage();
  }
}

//

const SkyboxName = 'background-skybox';

type CubeAssets = { [k in keyof CubeFaces]: Asset };

function hasAllFaces({ params: f }: SkyboxProps['faces']) {
  return !!(f.nx && f.ny && f.nz && f.px && f.py && f.pz);
}

/** The images of `faces`, all there (`hasAllFaces`) */
function getCubeAssets(assetManager: AssetManager, faces: SkyboxProps['faces']): CubeAssets {
  if (faces.name === 'urls') {
    return {
      nx: Asset.getUrlAsset(assetManager, faces.params.nx),
      ny: Asset.getUrlAsset(assetManager, faces.params.ny),
      nz: Asset.getUrlAsset(assetManager, faces.params.nz),
      px: Asset.getUrlAsset(assetManager, faces.params.px),
      py: Asset.getUrlAsset(assetManager, faces.params.py),
      pz: Asset.getUrlAsset(assetManager, faces.params.pz),
    };
  } else {
    return {
      nx: faces.params.nx!,
      ny: faces.params.ny!,
      nz: faces.params.nz!,
      px: faces.params.px!,
      py: faces.params.py!,
      pz: faces.params.pz!,
    };
  }
}

function getCubeFaces(assetManager: AssetManager, cubeAssets: CubeAssets): CubeFaces {
  const resolve = (asset: Asset) => {
    return assetManager
      .resolve(asset, 'binary')
      .run()
      .then((a) => new Blob([a.data]));
  };

  return {
    nx: resolve(cubeAssets.nx),
    ny: resolve(cubeAssets.ny),
    nz: resolve(cubeAssets.nz),
    px: resolve(cubeAssets.px),
    py: resolve(cubeAssets.py),
    pz: resolve(cubeAssets.pz),
  };
}

function getSkyboxHash(faces: SkyboxProps['faces']) {
  if (faces.name === 'urls') {
    return `${SkyboxName}_${faces.params.nx}|${faces.params.ny}|${faces.params.nz}|${faces.params.px}|${faces.params.py}|${faces.params.pz}`;
  } else {
    return `${SkyboxName}_${faces.params.nx?.id}|${faces.params.ny?.id}|${faces.params.nz?.id}|${faces.params.px?.id}|${faces.params.py?.id}|${faces.params.pz?.id}`;
  }
}

/** Of the images of `variant`; none without all of them */
export function getAroundHash({ name, params }: AroundProps) {
  if (name === 'skybox') return hasAllFaces(params.faces) ? getSkyboxHash(params.faces) : undefined;
  return params.source.params ? getImageHash(params.source) : undefined;
}

/** The images of `variant`, all there (`getAroundHash`): six faces (+x, -x, +y, -y, +z, -z) or one of all directions */
export function getAroundAssets(assetManager: AssetManager, { name, params }: AroundProps): Asset[] {
  if (name === 'panorama') return [getImageAsset(assetManager, params.source)];
  const { px, nx, py, ny, pz, nz } = getCubeAssets(assetManager, params.faces);
  return [px, nx, py, ny, pz, nz];
}

function getSkyboxTexture(
  ctx: GraphicsContext,
  assetManager: AssetManager,
  faces: SkyboxProps['faces'],
  onload?: (errored?: boolean) => void,
): { texture: Texture; assets: Asset[] } {
  const cubeAssets = getCubeAssets(assetManager, faces);
  const cubeFaces = getCubeFaces(assetManager, cubeAssets);
  const assets = [cubeAssets.nx, cubeAssets.ny, cubeAssets.nz, cubeAssets.px, cubeAssets.py, cubeAssets.pz];
  if (typeof HTMLImageElement === 'undefined') {
    console.error(`Missing "HTMLImageElement" required for background skybox`);
    onload?.(true);
    return { texture: createNullTexture(), assets };
  }

  const texture = ctx.resources.cubeTexture(cubeFaces, true, onload);
  return { texture, assets };
}

//

const ImageName = 'background-image';

export function getImageHash(source: ImageProps['source']) {
  if (source.name === 'url') {
    return `${ImageName}_${source.params}`;
  } else {
    return `${ImageName}_${source.params?.id}`;
  }
}

export function getImageAsset(assetManager: AssetManager, source: ImageProps['source']): Asset {
  return source.name === 'url'
    ? (assetManager.tryFindFilename(source.params) ?? Asset.getUrlAsset(assetManager, source.params))
    : source.params!;
}

function areImageTexturePropsEqual(sourceA: ImageProps['source'], sourceB: ImageProps['source']) {
  return getImageHash(sourceA) === getImageHash(sourceB);
}

function getImageTexture(
  ctx: GraphicsContext,
  assetManager: AssetManager,
  source: ImageProps['source'],
  onload?: (errored?: boolean) => void,
): { texture: Texture; asset: Asset } {
  const asset = getImageAsset(assetManager, source);

  if (typeof HTMLImageElement === 'undefined') {
    console.error(`Missing "HTMLImageElement" required for background image`);
    onload?.(true);
    return { texture: createNullTexture(), asset };
  }

  const texture = ctx.resources.texture('image-uint8', 'rgba', 'ubyte', 'linear');
  const load = async () => {
    const { data } = await assetManager.resolve(asset, 'binary').run();
    const url = URL.createObjectURL(new Blob([data]));
    try {
      await ctx.resources.loadImage(texture, url, undefined, 'background image');
    } finally {
      URL.revokeObjectURL(url);
    }
    texture.mipmap();
  };
  // the asset, the decode, the mipmaps and `onload` (the pass marks the image loaded) as one piece of pending work, so
  // that renders waiting for it draw the image
  ctx.resources.pending.track(
    load().then(
      () => onload?.(),
      () => onload?.(true),
    ),
    'background image',
  );
  return { texture, asset };
}

//

export const BackgroundSchema = {
  drawCount: ValueSpec('number'),
  instanceCount: ValueSpec('number'),
  aPosition: AttributeSpec('float32', 2, 0),
  tSkybox: TextureSpec('texture', 'rgba', 'ubyte', 'linear', undefined, { dimension: 'cube' }),
  tImage: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  uImageScale: UniformSpec('v2'),
  uImageOffset: UniformSpec('v2'),
  uTexSize: UniformSpec('v2'),
  uViewport: { ...UniformSpec('v4'), windowRect: 'pixels' as const },
  uViewportAdjusted: UniformSpec('b'),
  uViewDirectionProjectionInverse: UniformSpec('m4'),
  uGradientColorA: UniformSpec('v3'),
  uGradientColorB: UniformSpec('v3'),
  uGradientRatio: UniformSpec('f'),
  uBlur: UniformSpec('f'),
  uOpacity: UniformSpec('f'),
  uSaturation: UniformSpec('f'),
  uLightness: UniformSpec('f'),
  uRotation: UniformSpec('m3'),
  /** the colour decoded to linear light (`RendererProps.colorSpace` linear): the image, skybox, gradient */
  uLinearColor: UniformSpec('b'),
  dVariant: DefineSpec('string', ['skybox', 'image', 'verticalGradient', 'horizontalGradient', 'radialGradient']),
};
export const SkyboxShaderCode = ShaderCode('background', {
  shaderTextureLod: 'optional',
});
type BackgroundRenderable = ComputeRenderable<Values<typeof BackgroundSchema>>;

function getBackgroundRenderable(ctx: GraphicsContext, width: number, height: number): BackgroundRenderable {
  const values: Values<typeof BackgroundSchema> = {
    drawCount: ValueCell.create(6),
    instanceCount: ValueCell.create(1),
    aPosition: ValueCell.create(QuadPositions),
    tSkybox: ValueCell.create(createNullTexture()),
    tImage: ValueCell.create(createNullTexture()),
    uImageScale: ValueCell.create(Vec2()),
    uImageOffset: ValueCell.create(Vec2()),
    uTexSize: ValueCell.create(Vec2.create(width, height)),
    uViewport: ValueCell.create(Vec4()),
    uViewportAdjusted: ValueCell.create(true),
    uLinearColor: ValueCell.create(false),
    uViewDirectionProjectionInverse: ValueCell.create(Mat4()),
    uGradientColorA: ValueCell.create(Vec3()),
    uGradientColorB: ValueCell.create(Vec3()),
    uGradientRatio: ValueCell.create(0.5),
    uBlur: ValueCell.create(0),
    uOpacity: ValueCell.create(1),
    uSaturation: ValueCell.create(0),
    uLightness: ValueCell.create(0),
    uRotation: ValueCell.create(Mat3.identity()),
    dVariant: ValueCell.create('skybox'),
  };

  const schema = { ...BackgroundSchema };
  const renderItem = ctx.createComputeRenderItem('triangles', SkyboxShaderCode, schema, values);

  return createComputeRenderable(renderItem, values);
}
