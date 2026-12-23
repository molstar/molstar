/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The size of a picture an app makes (picture §1), DOM-free: sizes by name, a print size on paper at its dots an inch, and
// what a size may be. The smallest side is the caller's: how small a picture still says something is the app's to know.

/** A picture's size, pixels. */
export interface PictureSize {
  readonly width: number;
  readonly height: number;
}

/** A size by its name. */
export interface NamedSize<Id extends string = string> extends PictureSize {
  readonly id: Id;
  readonly label: string;
}

/** The sizes screens have names for. */
export const NamedSizes = [
  { id: 'hd', label: 'HD', width: 1280, height: 720 },
  { id: 'full-hd', label: 'Full HD', width: 1920, height: 1080 },
  { id: 'uhd', label: '4K', width: 3840, height: 2160 },
  { id: '8k', label: '8K', width: 7680, height: 4320 },
] as const satisfies readonly NamedSize[];
export type NamedSizeId = (typeof NamedSizes)[number]['id'];

/** The largest side of a canvas (Chrome's and Firefox's): a picture made by one is at most this. */
export const CanvasMaxSide = 32767;

/** What a print size is typed and shown in. */
export type PrintUnit = 'mm' | 'in';

/** A picture's size on paper: millimetres, whatever unit it is shown in, at `dpi` dots an inch. */
export interface PrintSize {
  readonly width: number;
  readonly height: number;
  readonly dpi: number;
}

/** A figure two columns wide, at what a journal prints. */
export const DefaultPrintSize: PrintSize = { width: 180, height: 120, dpi: 300 };

/** What a print size's fields take: a side in the unit shown, the dots an inch. */
export const PrintLimits = { side: { min: 1, max: 2000 }, dpi: { min: 36, max: 2400 } } as const;

const MmPerInch = 25.4;

/** A length typed in `unit`, in millimetres. */
export const toMm = (length: number, unit: PrintUnit): number => (unit === 'in' ? length * MmPerInch : length);

/** Millimetres as `unit` shows them: mm to a tenth, inches to a hundredth. The exact length is the one to keep. */
export function shownLength(mm: number, unit: PrintUnit): number {
  return unit === 'in' ? Math.round((mm / MmPerInch) * 100) / 100 : Math.round(mm * 10) / 10;
}

/** A length's pixels at `dpi`. */
export const lengthPixels = (length: number, unit: PrintUnit, dpi: number): number =>
  Math.round(unit === 'in' ? length * dpi : (length * dpi) / MmPerInch);

/** A print size's pixels. */
export const printPixels = (p: PrintSize): PictureSize => ({
  width: lengthPixels(p.width, 'mm', p.dpi),
  height: lengthPixels(p.height, 'mm', p.dpi),
});

/** What a size may be. */
export interface SizeBounds {
  readonly minSide: number;
  /** None: any. The least of what holds the picture (`CanvasMaxSide`, a format's `maxSide`). */
  readonly maxSide?: number;
  /** The most pixels in all (memory, a canvas's area). None: any. */
  readonly maxPixels?: number;
}

/** Which bound a size is past: a side too small (or no number), one too large, too many pixels. */
export type SizeProblem = 'small' | 'large' | 'many';

export function sizeProblem(size: PictureSize, bounds: SizeBounds): SizeProblem | undefined {
  const { width: w, height: h } = size;
  const { minSide, maxSide = Number.POSITIVE_INFINITY, maxPixels = Number.POSITIVE_INFINITY } = bounds;
  if (!(Number.isFinite(w) && Number.isFinite(h)) || w < minSide || h < minSide) return 'small';
  if (w > maxSide || h > maxSide) return 'large';
  return w * h > maxPixels ? 'many' : undefined;
}

/** The most dots an inch (whole) a print this large can have in `bounds`: what to say when it has too many. */
export function mostDpi(print: PrintSize, bounds: SizeBounds): number {
  const { maxSide = Number.POSITIVE_INFINITY, maxPixels = Number.POSITIVE_INFINITY } = bounds;
  const w = print.width / MmPerInch;
  const h = print.height / MmPerInch;
  let dpi = Math.floor(Math.min(maxSide / w, maxSide / h, Math.sqrt(maxPixels / (w * h))));
  if (!Number.isFinite(dpi)) return print.dpi;
  // the sides are whole pixels: rounded up, the last dot may be one too many
  while (dpi > 1) {
    const problem = sizeProblem(printPixels({ ...print, dpi }), { ...bounds, minSide: 0 });
    if (!problem) break;
    dpi--;
  }
  return dpi;
}
