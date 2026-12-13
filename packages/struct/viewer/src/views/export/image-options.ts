/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The Export view's image options, DOM-free (viewer › Export › Image): the resolutions and formats, the print size and
// its units, the crop (`CropBox` fractions, clamped; dragged by a handle) and the options' one form (`imageParams`).

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';

export type Resolution = 'viewport' | 'hd' | 'full-hd' | 'uhd' | '8k' | 'custom' | 'print';
export const Resolutions: readonly (readonly [Resolution, string])[] = [
  ['viewport', 'Viewport'],
  ['hd', 'HD'],
  ['full-hd', 'Full HD'],
  ['uhd', '4K'],
  ['8k', '8K'],
  ['custom', 'Custom'],
  ['print', 'Print'],
];

export type ImageFormat = 'png' | 'jpeg' | 'webp' | 'jpeg-hdr';
export const Formats: readonly (readonly [ImageFormat, string])[] = [
  ['png', 'PNG'],
  ['jpeg', 'JPEG'],
  ['jpeg-hdr', 'JPEG HDR (gain map)'],
  ['webp', 'WebP'],
];
/** Every format (the platform's are `imageFormats()`). */
export const AllFormats: readonly ImageFormat[] = ['png', 'jpeg', 'jpeg-hdr', 'webp'];
/** Whether `f` is a JPEG (no transparency; the file's extension `.jpg`). */
export const isJpeg = (f: ImageFormat) => f === 'jpeg' || f === 'jpeg-hdr';

export type PrintUnit = 'mm' | 'in';
export interface PrintSize {
  readonly width: number;
  readonly height: number;
  readonly unit: PrintUnit;
  readonly dpi: number;
}

/** A crop as fractions of the frame. */
export interface CropBox {
  readonly x: number;
  readonly y: number;
  readonly width: number;
  readonly height: number;
}

const MmPerIn = 25.4;
const round = (v: number, step: number) => Math.round(v / step) * step;

/** A print size in the other unit: the same paper, exact (rounded only where shown, `shownPrint`). */
export function convertPrint(p: PrintSize, unit: PrintUnit): PrintSize {
  if (p.unit === unit) return p;
  const k = unit === 'in' ? 1 / MmPerIn : MmPerIn;
  return { ...p, unit, width: p.width * k, height: p.height * k };
}

/** A print size as the form shows it: mm to a tenth, inches to a hundredth. */
export function shownPrint(p: PrintSize): PrintSize {
  const step = p.unit === 'in' ? 0.01 : 0.1;
  return { ...p, width: +round(p.width, step).toFixed(2), height: +round(p.height, step).toFixed(2) };
}

/** A crop kept inside the frame, at least `min` of it a side (a fraction, or one an axis: `minPx` of the frame). */
export function clampCrop(c: CropBox, min: number | { readonly x: number; readonly y: number } = 0.02): CropBox {
  const mx = typeof min === 'number' ? min : min.x;
  const my = typeof min === 'number' ? min : min.y;
  const width = Math.min(1, Math.max(mx, c.width));
  const height = Math.min(1, Math.max(my, c.height));
  return {
    x: Math.min(1 - width, Math.max(0, c.x)),
    y: Math.min(1 - height, Math.max(0, c.y)),
    width,
    height,
  };
}

/** What a drag on the crop holds: an edge, a corner (the compass), or the box itself (`move`). */
export type CropHandle = 'n' | 's' | 'e' | 'w' | 'ne' | 'nw' | 'se' | 'sw' | 'move';
export const CropHandles: readonly Exclude<CropHandle, 'move'>[] = ['nw', 'n', 'ne', 'e', 'se', 's', 'sw', 'w'];

/**
 * A crop dragged by a handle `dx`, `dy` (fractions of the frame): an edge or a corner moves while the opposite ones stay,
 * never past the frame nor under `min` a side; `move` shifts the box, kept inside.
 */
export function dragCrop(
  c: CropBox,
  handle: CropHandle,
  dx: number,
  dy: number,
  min: { readonly x: number; readonly y: number } = { x: 0.02, y: 0.02 },
): CropBox {
  if (handle === 'move') return clampCrop({ ...c, x: c.x + dx, y: c.y + dy }, min);
  let { x, y, width, height } = c;
  // an axis no edge of the handle is on stays exactly as it was
  if (handle.includes('w')) {
    const right = c.x + c.width;
    x = Math.min(right - min.x, Math.max(0, c.x + dx));
    width = right - x;
  } else if (handle.includes('e')) width = Math.max(min.x, Math.min(1 - c.x, c.width + dx));
  if (handle.includes('n')) {
    const bottom = c.y + c.height;
    y = Math.min(bottom - min.y, Math.max(0, c.y + dy));
    height = bottom - y;
  } else if (handle.includes('s')) height = Math.max(min.y, Math.min(1 - c.y, c.height + dy));
  return { x, y, width, height };
}

/** The largest side of a custom size: a canvas's in Chrome and Firefox */
const MaxSidePx = 32767;

/** Where a custom size tiles (`ExportPlan.tiles`, the summary's tile count) */
const TiledNote =
  "Past the GPU's largest render target the image renders in tiles: slower, and effects reaching past a tile read a lower-resolution view of the whole frame";

/**
 * The image's options as one form (v5's screenshot params, the design's order): Resolution with its Custom and Print
 * rows shown for their case, the crop's Expand, Format and its quality (JPEG HDR's headroom), Transparent, Axes, Scale,
 * Legend, Name.
 */
export function imageParams(formats: readonly ImageFormat[] = AllFormats) {
  return {
    resolution: PD.Select<Resolution>('viewport', Resolutions as [Resolution, string][], { label: 'Resolution' }),
    width: PD.Numeric(
      1920,
      // v5's minimum; a canvas's largest side (JPEG and WebP are encoded by one), the pixels bounded by
      // `config.export.image.maxPixels`
      { min: 128, max: MaxSidePx, step: 1 },
      { label: 'Width (px)', description: TiledNote, hideIf: (v: any) => v.resolution !== 'custom' },
    ),
    height: PD.Numeric(
      1080,
      { min: 128, max: MaxSidePx, step: 1 },
      { label: 'Height (px)', description: TiledNote, hideIf: (v: any) => v.resolution !== 'custom' },
    ),
    printWidth: PD.Numeric(
      180,
      { min: 1, max: 2000, step: 0.1 },
      { label: 'Width', hideIf: (v: any) => v.resolution !== 'print' },
    ),
    printHeight: PD.Numeric(
      120,
      { min: 1, max: 2000, step: 0.1 },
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
      300,
      { min: 36, max: 2400, step: 1 },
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
    format: PD.Select<ImageFormat>('png', Formats.filter(([f]) => formats.includes(f)) as [ImageFormat, string][], {
      label: 'Format',
    }),
    quality: PD.Numeric(
      0.9,
      { min: 0, max: 1, step: 0.01 },
      { label: 'Quality', hideIf: (v: any) => v.format === 'png' },
    ),
    // v5's JPEG HDR headroom
    headroom: PD.Numeric(
      4,
      { min: 1.5, max: 16, step: 0.5 },
      {
        label: 'HDR headroom',
        description:
          'The most light above white the HDR image keeps, as a multiple of white (4: two stops); brighter light is clipped',
        hideIf: (v: any) => v.format !== 'jpeg-hdr',
      },
    ),
    transparent: PD.Boolean(false, { label: 'Transparent', hideIf: (v: any) => isJpeg(v.format) }),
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
