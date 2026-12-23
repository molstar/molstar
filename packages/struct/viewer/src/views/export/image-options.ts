/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The Export view's image options, DOM-free (viewer › Export › Image): the resolutions (ui's sizes by name and the
// view's own, a custom and a print size), the formats and the options' one form (`imageParams`).

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { type PictureFormatId, PictureFormats, pictureFormat } from '@molstar/ui/picture/format';
import {
  CanvasMaxSide,
  NamedSizes,
  type NamedSizeId,
  PrintLimits,
  type PrintSize,
  type PrintUnit,
} from '@molstar/ui/picture/size';

export type Resolution = 'viewport' | NamedSizeId | 'custom' | 'print';
export const Resolutions: readonly (readonly [Resolution, string])[] = [
  ['viewport', 'Viewport'],
  ...NamedSizes.map((s) => [s.id, s.label] as const),
  ['custom', 'Custom'],
  ['print', 'Print'],
];

/** A figure two columns wide, at what a journal prints. */
export const FigureSize: PrintSize = { width: 180, height: 120, unit: 'mm', dpi: 300 };

/** Where a custom size tiles (`ExportPlan.tiles`, the summary's tile count) */
const TiledNote =
  "Past the GPU's largest render target the image renders in tiles: slower, and effects reaching past a tile read a lower-resolution view of the whole frame";

/**
 * The image's options as one form (v5's screenshot params, the design's order): Resolution with its Custom and Print
 * rows shown for their case, the crop's Expand, Format and its quality (JPEG HDR's headroom), Transparent, Axes, Scale,
 * Legend, Name.
 */
export function imageParams(formats: readonly PictureFormatId[] = PictureFormats.map((f) => f.id)) {
  return {
    resolution: PD.Select<Resolution>('viewport', Resolutions as [Resolution, string][], { label: 'Resolution' }),
    width: PD.Numeric(
      1920,
      // v5's minimum; a canvas's largest side (JPEG and WebP are encoded by one), the pixels bounded by
      // `config.export.image.maxPixels`
      { min: 128, max: CanvasMaxSide, step: 1 },
      { label: 'Width (px)', description: TiledNote, hideIf: (v: any) => v.resolution !== 'custom' },
    ),
    height: PD.Numeric(
      1080,
      { min: 128, max: CanvasMaxSide, step: 1 },
      { label: 'Height (px)', description: TiledNote, hideIf: (v: any) => v.resolution !== 'custom' },
    ),
    printWidth: PD.Numeric(
      FigureSize.width,
      { ...PrintLimits.side, step: 0.1 },
      { label: 'Width', hideIf: (v: any) => v.resolution !== 'print' },
    ),
    printHeight: PD.Numeric(
      FigureSize.height,
      { ...PrintLimits.side, step: 0.1 },
      { label: 'Height', hideIf: (v: any) => v.resolution !== 'print' },
    ),
    unit: PD.Select<PrintUnit>(
      'mm',
      [
        ['mm', 'mm'],
        ['in', 'in'],
      ],
      { label: 'Unit', hideIf: (v: any) => v.resolution !== 'print' },
    ),
    dpi: PD.Numeric(
      FigureSize.dpi,
      { ...PrintLimits.dpi, step: 1 },
      { label: 'DPI', hideIf: (v: any) => v.resolution !== 'print' },
    ),
    // whether there is a crop (Auto-crop on, or a box): the model's, not drawn; Expand shown only with one
    hasCrop: PD.Boolean(true, { isHidden: true }),
    // the crop's margin, Auto-crop's and a drawn box's: frame pixels, the same on every side whatever the box's shape
    expand: PD.Numeric(
      0,
      { min: 0, max: 1024, step: 1 },
      {
        label: 'Expand (px)',
        description: 'Frame pixels added around the crop on each side, inside the frame',
        hideIf: (v: any) => !v.hasCrop,
      },
    ),
    // only the formats the platform encodes (WebP where the browser writes it)
    format: PD.Select<PictureFormatId>(
      'png',
      PictureFormats.filter((f) => formats.includes(f.id)).map((f) => [f.id, f.label] as [PictureFormatId, string]),
      { label: 'Format' },
    ),
    quality: PD.Numeric(
      0.9,
      { min: 0, max: 1, step: 0.01 },
      { label: 'Quality', hideIf: (v: any) => !pictureFormat(v.format).lossy },
    ),
    // v5's JPEG HDR headroom
    headroom: PD.Numeric(
      4,
      { min: 1.5, max: 16, step: 0.5 },
      {
        label: 'HDR headroom',
        description:
          'The most light above white the HDR image keeps, as a multiple of white (4: two stops); brighter light is clipped',
        hideIf: (v: any) => !pictureFormat(v.format).hdr,
      },
    ),
    transparent: PD.Boolean(false, { label: 'Transparent', hideIf: (v: any) => !pictureFormat(v.format).transparency }),
    axes: PD.Boolean(false, { label: 'Axes' }),
    scale: PD.Boolean(false, { label: 'Scale' }),
    legend: PD.Boolean(false, { label: 'Legend', description: 'The color themes in use' }),
    name: PD.Text('', { label: 'Name', placeholder: 'molstar-image' }),
    // v5's path tracer option, for an image with the look's illumination on (its iteration time retired: an image
    // traces at the quality its iteration sets)
    extraIterations: PD.Numeric(
      1,
      { min: 0, max: 5, step: 1 },
      {
        label: 'Extra iterations',
        description: "The path tracer's iterations doubled this many times (with the look's illumination on)",
      },
    ),
    // the engine's guard band (`ImageRequest.guardBand`); the form's default the config's (`ExportImageModel`)
    guardBand: PD.Boolean(false, {
      label: 'Guard band',
      description:
        'Renders past the image edges, so that occlusion, shadows, outlines and bloom near them see what lies outside (slower)',
    }),
  };
}
/**
 * The shared frame's options (viewer › Export, Outputs): Resolution with its rows, the crop's Expand, Axes, Scale,
 * Legend; drawn for every
 * output and kept when the switch flips. The rest (Format, its quality, Transparent, Name, the path tracer's) are the
 * image's own.
 */
export const FrameKeys = [
  'resolution',
  'width',
  'height',
  'printWidth',
  'printHeight',
  'unit',
  'dpi',
  'hasCrop',
  'expand',
  'axes',
  'scale',
  'legend',
] as const;

/** The params of `params` named in `keys` (or all but them, `except`), in their order. */
export function pickParams<P extends PD.Params>(params: P, keys: readonly string[], except = false): PD.Params {
  return Object.fromEntries(Object.entries(params).filter(([k]) => keys.includes(k) !== except));
}

/** The image's options with every format (the platform's are `imageParams(formats)`). */
export const ImageParams = imageParams();
export type ImageValues = PD.Values<typeof ImageParams>;
