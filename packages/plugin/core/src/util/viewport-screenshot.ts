/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { Viewport } from '@molstar/graphics/canvas3d/camera/util';
import { CameraHelperParams } from '@molstar/graphics/canvas3d/helper/camera-helper';
import type { IlluminationProps } from '@molstar/graphics/canvas3d/passes/illumination';
import { ImagePass } from '@molstar/graphics/canvas3d/passes/image';
import type { PostprocessingProps } from '@molstar/graphics/canvas3d/passes/postprocessing';
import { lightModeImageFormat } from '@molstar/graphics/canvas3d/light-mode';
import { canvasToBlob } from '@molstar/graphics/canvas3d/util';
import { equalEps } from '@molstar/core/math/linear-algebra/3d/common';
import { computeGainMap, writeGainMapJpeg } from '@molstar/io/writer/gain-map-jpeg';
import { PluginComponent } from '@molstar/plugin/state/component';
import { PluginStateObject } from '@molstar/plugin/state/objects';
import { StateSelection } from '@molstar/core/state';
import { RuntimeContext, Task } from '@molstar/core/task';
import { Color } from '@molstar/core/util/color';
import { download } from '@molstar/core/util/download';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { SetUtils } from '@molstar/core/util/set';
import type { PluginContext } from '@molstar/plugin/context';

export namespace ViewportScreenshotHelper {
  export type ResolutionSettings = PD.Values<ReturnType<ViewportScreenshotHelper['createParams']>>['resolution'];
  export type ResolutionTypes = ResolutionSettings['name'];
}

export type ViewportScreenshotHelperParams = PD.Values<ReturnType<ViewportScreenshotHelper['createParams']>>;

/** An image format of the helper's values (`ViewportScreenshotHelperParams['format']`) */
type ImageFormat = ViewportScreenshotHelperParams['format'];

function checkWebPSupport() {
  // adapted from https://stackoverflow.com/a/27232658
  const elem = document.createElement('canvas');

  if (!!(elem.getContext && elem.getContext('2d'))) {
    // was able or not to get WebP representation
    return elem.toDataURL('image/webp').indexOf('data:image/webp') === 0;
  } else {
    // very old browser like IE 8, canvas not supported
    return false;
  }
}

/** The largest side of a custom size: a canvas's largest area is 16384² (Chrome) */
const MaxSidePx = 16384;

export class ViewportScreenshotHelper extends PluginComponent {
  private createParams() {
    // a canvas's largest area (the image is encoded by one); past the device's render target it renders in tiles
    const max = MaxSidePx;
    const tiled = this.plugin.canvas3d ? ImagePass.maxTargetSize(this.plugin.canvas3d.graphics) : undefined;
    const note = `Past ${tiled ? `${tiled} px, ` : ''}the GPU's largest render target, the image renders in tiles: slower, and effects reaching past a tile read a lower-resolution view of the whole frame`;
    return {
      resolution: PD.MappedStatic(
        'viewport',
        {
          viewport: PD.Group({}),
          hd: PD.Group({}),
          'full-hd': PD.Group({}),
          'ultra-hd': PD.Group({}),
          '8k-ultra-hd': PD.Group({}),
          custom: PD.Group(
            {
              width: PD.Numeric(1920, { min: 128, max, step: 1 }, { description: note }),
              height: PD.Numeric(1080, { min: 128, max, step: 1 }, { description: note }),
            },
            { isFlat: true },
          ),
        },
        {
          options: [
            ['viewport', 'Viewport'],
            ['hd', 'HD (1280 x 720)'],
            ['full-hd', 'Full HD (1920 x 1080)'],
            ['ultra-hd', 'Ultra HD (3840 x 2160)'],
            ['8k-ultra-hd', '8K Ultra HD (7680 x 4320)'],
            ['custom', 'Custom'],
          ],
        },
      ),
      format: PD.MappedStatic(
        'png',
        {
          png: PD.Group({}),
          webp: PD.Group({
            quality: PD.Numeric(0.9, { min: 0, max: 1, step: 0.01 }),
          }),
          jpeg: PD.Group({
            quality: PD.Numeric(0.9, { min: 0, max: 1, step: 0.01 }),
          }),
          'jpeg-hdr': PD.Group({
            quality: PD.Numeric(0.9, { min: 0, max: 1, step: 0.01 }),
            headroom: HdrHeadroomParam,
          }),
        },
        {
          options: [
            ['png', 'PNG'],
            ['jpeg', 'JPEG'],
            ['jpeg-hdr', 'JPEG HDR (gain map)'],
            ...(checkWebPSupport() ? [['webp', 'WebP'] as ['webp', string]] : []),
          ],
        },
      ),
      transparent: PD.Boolean(false),
      axes: CameraHelperParams.axes,
      scale: { ...CameraHelperParams.scale, label: 'Scale Line' },
      illumination: PD.Group({
        extraIterations: PD.Numeric(1, { min: 0, max: 5, step: 1 }),
      }),
    };
  }
  private _params: ReturnType<ViewportScreenshotHelper['createParams']> = void 0 as any;
  get params() {
    if (this._params) return this._params;
    return (this._params = this.createParams());
  }

  readonly behaviors = {
    values: this.ev.behavior<ViewportScreenshotHelperParams>({
      transparent: this.params.transparent.defaultValue,
      format: { name: 'png', params: {} },
      axes: { name: 'off', params: {} },
      scale: { name: 'off', params: {} },
      resolution: this.params.resolution.defaultValue,
      illumination: this.params.illumination.defaultValue,
    }),
    cropParams: this.ev.behavior<{ auto: boolean; relativePadding: number }>({ auto: true, relativePadding: 0.1 }),
    relativeCrop: this.ev.behavior<Viewport>({ x: 0, y: 0, width: 1, height: 1 }),
  };

  readonly events = {
    previewed: this.ev<any>(),
  };

  get values() {
    return this.behaviors.values.value;
  }

  get cropParams() {
    return this.behaviors.cropParams.value;
  }

  get relativeCrop() {
    return this.behaviors.relativeCrop.value;
  }

  private getCanvasSize() {
    const size = this.plugin.canvas3d?.graphics.getDrawingBufferSize();
    return {
      width: size?.width || 0,
      height: size?.height || 0,
    };
  }

  private getSize() {
    const values = this.values;
    switch (values.resolution.name) {
      case 'viewport':
        return this.getCanvasSize();
      case 'hd':
        return { width: 1280, height: 720 };
      case 'full-hd':
        return { width: 1920, height: 1080 };
      case 'ultra-hd':
        return { width: 3840, height: 2160 };
      case '8k-ultra-hd':
        return { width: 7680, height: 4320 };
      default:
        return { width: values.resolution.params.width, height: values.resolution.params.height };
    }
  }

  private getPostprocessingProps() {
    const c = this.plugin.canvas3d!;
    const aoProps = c.props.postprocessing.occlusion;
    return {
      ...c.props.postprocessing,
      occlusion:
        aoProps.name === 'on'
          ? {
              name: 'on',
              params: {
                ...aoProps.params,
                samples: 128,
                resolutionScale: c.graphics.pixelRatio,
                transparentThreshold: 1,
              },
            }
          : aoProps,
    } as PostprocessingProps;
  }

  private getIlluminationProps(isPreview: boolean) {
    const c = this.plugin.canvas3d!;
    const giProps = c.props.illumination;
    // an image traces at the quality its iteration sets, never adapted to the frame time (`ImagePass`)
    const { extraIterations } = this.values.illumination;
    return {
      ...giProps,
      enabled: isPreview ? false : giProps.enabled,
      maxIterations: Math.ceil(
        Math.log2(Math.pow(2, giProps.maxIterations + extraIterations) * giProps.rendersPerFrame[1]),
      ),
      denoiseThreshold: [giProps.denoiseThreshold[0], giProps.denoiseThreshold[0]],
      rendersPerFrame: [1, 1],
    } as IlluminationProps;
  }

  private createPass(isPreview: boolean) {
    const c = this.plugin.canvas3d!;
    const { floatRenderTarget } = c.graphics.capabilities;
    return c.getImagePass({
      transparentBackground: this.values.transparent,
      cameraHelper: { axes: this.values.axes, scale: this.values.scale },
      multiSample: {
        ...c.props.multiSample,
        mode: isPreview ? 'off' : 'on',
        sampleLevel: floatRenderTarget ? 4 : 2,
        reuseOcclusion: false,
      },
      postprocessing: this.getPostprocessingProps(),
      marking: { ...c.props.marking },
      clipGhost: c.props.clipGhost,
      // the canvas's transparency and volume quality: the image as the canvas draws it
      dpoitIterations: c.props.dpoitIterations,
      volumeResolutionScale: c.props.volumeResolutionScale,
      illumination: this.getIlluminationProps(isPreview),
    });
  }

  private _previewPass: ImagePass | undefined;
  private get previewPass() {
    return this._previewPass || (this._previewPass = this.createPass(true));
  }

  private _imagePass: ImagePass | undefined;
  get imagePass() {
    if (this._imagePass) {
      const c = this.plugin.canvas3d!;
      this._imagePass.setProps({
        cameraHelper: { axes: this.values.axes, scale: this.values.scale },
        transparentBackground: this.values.transparent,
        postprocessing: this.getPostprocessingProps(),
        marking: { ...c.props.marking },
        // the canvas's ghost of what clip objects remove, as its marking: the image as the canvas shows it
        clipGhost: c.props.clipGhost,
        // the canvas's transparency and volume quality: the image as the canvas draws it
        dpoitIterations: c.props.dpoitIterations,
        volumeResolutionScale: c.props.volumeResolutionScale,
        illumination: this.getIlluminationProps(false),
      });
      return this._imagePass;
    }
    return (this._imagePass = this.createPass(false));
  }

  getFilename(extension?: string) {
    if (typeof extension !== 'string') extension = extensionOf(this.values.format);
    const models = this.plugin.state.data
      .select(StateSelection.Generators.rootsOfType(PluginStateObject.Molecule.Model))
      .map((s) => s.obj!.data);
    const uniqueIds = new Set<string>();
    models.forEach((m) => uniqueIds.add(m.entryId.toUpperCase()));
    const idString = SetUtils.toArray(uniqueIds).join('-');
    return `${idString || 'molstar-image'}${extension}`;
  }

  private canvas = (function () {
    const canvas = document.createElement('canvas');
    return canvas;
  })();

  private previewCanvas = (function () {
    const canvas = document.createElement('canvas');
    return canvas;
  })();

  private previewData = {
    image: { data: new Uint8ClampedArray(1), width: 1, height: 0 } as ImageData,
    background: Color(0),
    transparent: false,
  };

  resetCrop() {
    this.behaviors.relativeCrop.next({ x: 0, y: 0, width: 1, height: 1 });
  }

  toggleAutocrop() {
    if (this.cropParams.auto) {
      this.behaviors.cropParams.next({ ...this.cropParams, auto: false });
      this.resetCrop();
    } else {
      this.behaviors.cropParams.next({ ...this.cropParams, auto: true });
    }
  }

  get isFullFrame() {
    const crop = this.relativeCrop;
    return (
      equalEps(crop.x, 0, 1e-5) &&
      equalEps(crop.y, 0, 1e-5) &&
      equalEps(crop.width, 1, 1e-5) &&
      equalEps(crop.height, 1, 1e-5)
    );
  }

  autocrop(relativePadding = this.cropParams.relativePadding) {
    const { data, width, height } = this.previewData.image;
    const isTransparent = this.previewData.transparent;
    // the background as the image has it (`ImagePass.backgroundIn`: tone mapping maps it), within 2 levels (the
    // output step's dither)
    const bg = ImagePass.backgroundIn(data, width, height, this.previewData.background);
    const br = (bg >> 16) & 255;
    const bgg = (bg >> 8) & 255;
    const bb = bg & 255;

    let l = width,
      r = 0,
      t = height,
      b = 0;

    for (let j = 0; j < height; j++) {
      const jj = j * width;
      for (let i = 0; i < width; i++) {
        const o = 4 * (jj + i);

        if (isTransparent) {
          if (data[o + 3] === 0) continue;
        } else {
          if (
            data[o + 3] === 255 &&
            Math.abs(data[o] - br) <= 2 &&
            Math.abs(data[o + 1] - bgg) <= 2 &&
            Math.abs(data[o + 2] - bb) <= 2
          )
            continue;
        }

        if (i < l) l = i;
        if (i > r) r = i;
        if (j < t) t = j;
        if (j > b) b = j;
      }
    }

    if (l > r) {
      const x = l;
      l = r;
      r = x;
    }

    if (t > b) {
      const x = t;
      t = b;
      b = x;
    }

    const tw = r - l + 1,
      th = b - t + 1;
    l -= relativePadding * tw;
    r += relativePadding * tw;
    t -= relativePadding * th;
    b += relativePadding * th;

    const crop: Viewport = {
      x: Math.max(0, l / width),
      y: Math.max(0, t / height),
      width: Math.min(1, (r - l + 1) / width),
      height: Math.min(1, (b - t + 1) / height),
    };

    this.behaviors.relativeCrop.next(crop);
  }

  getPreview(ctx: RuntimeContext, maxDim = 320) {
    // not a capture: a preview never reads the format, and the classic panel previews on every draw
    return this.preview(ctx, maxDim);
  }

  private async preview(ctx: RuntimeContext, maxDim: number) {
    const { width, height } = this.getSize();
    if (width <= 0 || height <= 0) return;

    const f = width / height;

    let w = 0,
      h = 0;
    if (f > 1) {
      w = maxDim;
      h = Math.round(maxDim / f);
    } else {
      h = maxDim;
      w = Math.round(maxDim * f);
    }

    const canvasProps = this.plugin.canvas3d!.props;
    this.previewPass.setProps({
      cameraHelper: { axes: this.values.axes, scale: this.values.scale },
      transparentBackground: this.values.transparent,
      postprocessing: canvasProps.postprocessing,
      marking: canvasProps.marking,
      clipGhost: canvasProps.clipGhost,
      dpoitIterations: canvasProps.dpoitIterations,
      volumeResolutionScale: canvasProps.volumeResolutionScale,
    });

    const imageData = await this.previewPass.getImageData(ctx, w, h);
    const canvas = this.previewCanvas;
    canvas.width = imageData.width;
    canvas.height = imageData.height;

    this.previewData.image = imageData;
    this.previewData.background = canvasProps.renderer.backgroundColor;
    this.previewData.transparent = this.values.transparent;

    const canvasCtx = canvas.getContext('2d');
    if (!canvasCtx) throw new Error('Could not create canvas 2d context');
    canvasCtx.putImageData(imageData, 0, 0);
    if (this.cropParams.auto) this.autocrop();

    this.events.previewed.next(void 0);
    return { canvas, width: w, height: h };
  }

  getSizeAndViewport() {
    const { width, height } = this.getSize();
    const crop = this.relativeCrop;
    const viewport: Viewport = {
      x: Math.floor(crop.x * width),
      y: Math.floor(crop.y * height),
      width: Math.ceil(crop.width * width),
      height: Math.ceil(crop.height * height),
    };
    if (viewport.width + viewport.x > width) viewport.width = width - viewport.x;
    if (viewport.height + viewport.y > height) viewport.height = height - viewport.y;
    return { width, height, viewport };
  }

  /**
   * Renders the image into `canvas` (the standard one); with the HDR JPEG format also in the extended range (the light
   * above white kept, `ImagePass.getHdrImagePixels`): its gain map against the standard image, undefined where nothing
   * is brighter than white or the context has no half-float targets (another format: the standard image only)
   */
  private async draw(ctx: RuntimeContext, format: ImageFormat) {
    const { width, height, viewport } = this.getSizeAndViewport();
    if (width <= 0 || height <= 0) return;

    this.plugin.animationLoop.stop({ noDraw: true });
    try {
      await ctx.update('Rendering image...');
      const pass = this.imagePass;
      await pass.updateBackground();
      const imageData = await pass.getImageData(ctx, width, height, viewport);
      let gainMap: ReturnType<typeof computeGainMap>;
      let noHdr = false;
      if (format.name === 'jpeg-hdr') {
        await ctx.update('Rendering the HDR image...');
        const hdr = await pass.getHdrImagePixels(ctx, width, height, viewport);
        if (hdr) {
          gainMap = computeGainMap(imageData.data, hdr.array, hdr.width, hdr.height, {
            maxBoost: format.params.headroom,
          });
        } else {
          noHdr = true;
        }
      }

      await ctx.update('Encoding image...');
      putImage(this.canvas, imageData);
      return { gainMap, noHdr };
    } finally {
      this.plugin.animationLoop.start({ immediate: true });
    }
  }

  /**
   * The image's bytes in `format` and its quality: the canvas's encoding, or for the HDR JPEG the standard image with
   * its gain map (a plain JPEG where there is none: logged)
   */
  private async encode(ctx: RuntimeContext, format: ImageFormat) {
    const drawn = await this.draw(ctx, format);
    await ctx.update('Converting image...');
    const quality = qualityOf(format);
    const base = await canvasToBlob(this.canvas, mimeTypeOf(format), quality);
    if (format.name !== 'jpeg-hdr') return base;
    const gainMap = drawn?.gainMap;
    if (!gainMap) {
      this.plugin.log.message(
        drawn?.noHdr
          ? 'This device has no half-float images for HDR: saved as a standard JPEG.'
          : 'Nothing in the image is brighter than white: saved as a standard JPEG.',
      );
      return base;
    }
    const mapCanvas = this.gainMapCanvas;
    putImage(mapCanvas, new ImageData(new Uint8ClampedArray(gainMap.data), gainMap.width, gainMap.height));
    const map = await canvasToBlob(mapCanvas, 'image/jpeg', quality);
    const bytes = writeGainMapJpeg(
      new Uint8Array(await base.arrayBuffer()),
      new Uint8Array(await map.arrayBuffer()),
      gainMap.metadata,
    );
    return new Blob([bytes as Uint8Array<ArrayBuffer>], { type: 'image/jpeg' });
  }

  private gainMapCanvas = (function () {
    if (typeof document === 'undefined') return void 0 as any as HTMLCanvasElement;
    return document.createElement('canvas');
  })();

  private copyToClipboardTask() {
    const cb = navigator.clipboard as any;

    if (!cb?.write) {
      this.plugin.log.error('clipboard.write not supported!');
      return;
    }

    // a PNG whatever the format: the clipboard takes no other image (`clipboard.write` refuses a JPEG or WebP), and
    // an image pasted has no gain map to keep
    return Task.create('Copy Image', (ctx) =>
      this.capture(async () => {
        await this.draw(ctx, { name: 'png', params: {} });
        await ctx.update('Converting image...');
        const blob = await canvasToBlob(this.canvas, 'image/png');
        const item = new ClipboardItem({ 'image/png': blob });
        await cb.write([item]);
        this.plugin.log.message('Image copied to clipboard.');
      }),
    );
  }

  /**
   * Runs one capture, the format not followed while it runs (`followLightMode`): the values set for it stay as they
   * are; a light mode or transparency changed meanwhile is followed once the last capture ends
   */
  private async capture<T>(f: () => Promise<T>): Promise<T> {
    this.capturing++;
    try {
      return await f();
    } finally {
      this.capturing--;
      if (!this.capturing && this.followPending) {
        this.followPending = false;
        this.followLightMode();
      }
    }
  }

  getImageDataUri() {
    return this.plugin.runTask(
      Task.create('Generate Image', (ctx) =>
        this.capture(async () => {
          // the format read once: the bytes and their type of the same one
          const format = this.values.format;
          if (format.name === 'jpeg-hdr') return blobToDataUri(await this.encode(ctx, format));
          await this.draw(ctx, format);
          await ctx.update('Converting image...');
          return this.canvas.toDataURL(mimeTypeOf(format));
        }),
      ),
    );
  }

  /** The image as bytes, in the format and with the quality the values say (what the download writes). */
  getImageBlob() {
    return this.plugin.runTask(
      Task.create('Generate Image', (ctx) => this.capture(() => this.encode(ctx, this.values.format))),
    );
  }

  copyToClipboard() {
    const task = this.copyToClipboardTask();
    if (!task) return;
    return this.plugin.runTask(task);
  }

  private downloadTask(filename?: string) {
    return Task.create('Download Image', (ctx) =>
      this.capture(async () => {
        // the format read once: the file's bytes and its extension of the same one
        const format = this.values.format;
        const blob = await this.encode(ctx, format);
        await ctx.update('Downloading image...');
        download(blob, filename ?? this.getFilename(extensionOf(format)));
      }),
    );
  }

  download(filename?: string) {
    return this.plugin.runTask(this.downloadTask(filename), { useOverlay: true });
  }

  /**
   * The format set to follow the light mode (`lightModeImageFormat`), while the values hold it: another one there is the
   * person's (or an application's) and stays
   */
  private followedFormat: string = 'png';

  /** The captures running (`capture`): the format not followed meanwhile, but once they end (`followPending`) */
  private capturing = 0;
  private followPending = false;
  /** the light mode and transparency last followed: the format follows a change of these only */
  private followed: { lightMode: unknown; transparent: boolean } | undefined = undefined;

  private followLightMode() {
    if (this.capturing) {
      this.followPending = true;
      return;
    }
    const { lightMode } = this.plugin;
    const { transparent } = this.values;
    if (this.followed?.lightMode === lightMode && this.followed.transparent === transparent) return;
    this.followed = { lightMode, transparent };
    const name = lightModeImageFormat(lightMode, transparent);
    const current = this.values.format.name;
    if (current !== this.followedFormat || current === name) return;
    const params = PD.getDefaultValues((this.params.format.map(name) as PD.Group<PD.Params>).params);
    this.followedFormat = name;
    this.behaviors.values.next({
      ...this.values,
      format: { name, params } as ViewportScreenshotHelperParams['format'],
    });
  }

  constructor(private plugin: PluginContext) {
    super();
    this.followLightMode();
    this.subscribe(plugin.events.canvas3d.settingsUpdated, () => this.followLightMode());
    // transparent turned on or off: a followed format with alpha or without (`lightModeImageFormat`)
    this.subscribe(this.behaviors.values, () => this.followLightMode());
  }
}

declare const ClipboardItem: any;

function mimeTypeOf(format: ImageFormat) {
  return `image/${format.name === 'jpeg-hdr' ? 'jpeg' : format.name}`;
}

function extensionOf(format: ImageFormat) {
  return format.name === 'jpeg' || format.name === 'jpeg-hdr' ? '.jpg' : `.${format.name}`;
}

function qualityOf(format: ImageFormat) {
  return format.name === 'png' ? undefined : (format.params.quality ?? 0.9);
}

/** The most light above white an HDR JPEG keeps (its gain map's headroom), linear */
export const HdrHeadroomParam = PD.Numeric(
  4,
  { min: 1.5, max: 16, step: 0.5 },
  {
    label: 'HDR headroom',
    description:
      'The most light above white the HDR image keeps, as a multiple of white (4: two stops); brighter light is clipped',
  },
);

function putImage(canvas: HTMLCanvasElement, imageData: ImageData) {
  canvas.width = imageData.width;
  canvas.height = imageData.height;
  const ctx = canvas.getContext('2d');
  if (!ctx) throw new Error('Could not create canvas 2d context');
  ctx.putImageData(imageData, 0, 0);
}

function blobToDataUri(blob: Blob) {
  return new Promise<string>((resolve, reject) => {
    const reader = new FileReader();
    reader.onload = () => resolve(reader.result as string);
    reader.onerror = () => reject(reader.error);
    reader.readAsDataURL(blob);
  });
}
