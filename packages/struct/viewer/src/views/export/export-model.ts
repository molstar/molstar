/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Export view's models (viewer › Export), DOM-free: the image's options as v5's screenshot and the design have them
// (Resolution, Format, Transparent, Axes, Scale, Legend, Name, the crop), resolved by `export.image`'s rules (the plugin's
// `models.export`) and run through it; the camera's facts; the session, the state, the upload and the models as
// their commands. What saves a file and what copies are ports (the view's: a download, the clipboard).

import { batch, derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { fovNormalizedCameraPosition } from '@molstar/core/util/camera';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import type { SessionLevel, StructFile, StructPlugin, StructResult } from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';
import type { ExportPreview } from '@molstar/struct-plugin/features/export/index';
import type { ExportPlan, ImageRequest } from '@molstar/struct-plugin/features/export/plan';
import { contentBox } from '@molstar/struct-plugin/features/export/render';
import type { CanvasLook } from '@molstar/struct-plugin/features/canvas/look';

/** What the view lends the models: saving a file, copying an image or text. */
export interface ExportPorts {
  save(file: StructFile): Promise<void> | void;
  /**
   * Copies a PNG given as a promise: the clipboard's item is made at once, inside the person's gesture (Safari takes a
   * write only there, its data a promise); none where the page has no clipboard for images (the image shown to copy by
   * hand instead, EC-192).
   */
  copyImage?(png: Promise<Blob>): Promise<void>;
  copyText?(text: string): Promise<void>;
}

/** The request's options a view may leave out, each cleared when it does (`ExportModel.edit` merges). */
const cleared: Pick<ImageRequest, 'crop' | 'transparent' | 'overlays' | 'quality' | 'illumination'> = {
  crop: undefined,
  transparent: undefined,
  overlays: undefined,
  quality: undefined,
  illumination: undefined,
};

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

export type ImageFormat = 'png' | 'jpeg' | 'webp';
export const Formats: readonly (readonly [ImageFormat, string])[] = [
  ['png', 'PNG'],
  ['jpeg', 'JPEG'],
  ['webp', 'WebP'],
];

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

/**
 * The image's options as one form (v5's screenshot params, the design's order): Resolution with its Custom and Print
 * rows shown for their case, Format and its quality, Transparent, Axes, Scale, Legend, Name.
 */
export function imageParams(formats: readonly ImageFormat[] = ['png', 'jpeg', 'webp']) {
  return {
    resolution: PD.Select<Resolution>('viewport', Resolutions as [Resolution, string][], { label: 'Resolution' }),
    width: PD.Numeric(
      1920,
      // v5's minimum
      { min: 128, max: 16384, step: 1 },
      { label: 'Width (px)', hideIf: (v: any) => v.resolution !== 'custom' },
    ),
    height: PD.Numeric(
      1080,
      { min: 128, max: 16384, step: 1 },
      { label: 'Height (px)', hideIf: (v: any) => v.resolution !== 'custom' },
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
    // only the formats the platform encodes (WebP where the browser writes it)
    format: PD.Select<ImageFormat>('png', Formats.filter(([f]) => formats.includes(f)) as [ImageFormat, string][], {
      label: 'Format',
    }),
    quality: PD.Numeric(
      0.9,
      { min: 0, max: 1, step: 0.01 },
      { label: 'Quality', hideIf: (v: any) => v.format === 'png' },
    ),
    transparent: PD.Boolean(false, { label: 'Transparent', hideIf: (v: any) => v.format === 'jpeg' }),
    axes: PD.Boolean(false, { label: 'Axes' }),
    scale: PD.Boolean(false, { label: 'Scale' }),
    legend: PD.Boolean(false, { label: 'Legend', description: 'The color themes in use' }),
    name: PD.Text('', { label: 'Name', placeholder: 'molstar-image' }),
    // v5's path tracer options, for an image with the look's illumination on
    extraIterations: PD.Numeric(
      1,
      { min: 0, max: 5, step: 1 },
      {
        label: 'Extra iterations',
        description: "The path tracer's iterations doubled this many times (with the look's illumination on)",
      },
    ),
    targetIterationTimeMs: PD.Numeric(
      300,
      { min: 100, max: 3000, step: 10 },
      { label: 'Iteration time (ms)', description: 'How long an iteration of the path tracer may take' },
    ),
  };
}
/** The image's options with every format (the platform's are `imageParams(formats)`). */
export const ImageParams = imageParams();
export type ImageValues = PD.Values<typeof ImageParams>;

/** The Image section's options (the viewer spec's `export`). */
export interface ExportImageOptions {
  /** How long Download with Auto-crop waits for the preview to settle (`viewerSpec.export.frame.maxWaitMs`, 2,000). */
  readonly maxWaitMs?: number;
  /** The preview's long side (px, 320). */
  readonly previewPx?: number;
  /** The preview again this long after what it shows changed (ms, 300). */
  readonly debounceMs?: number;
  /** The formats the platform encodes (`imageFormats()` in a page); default all three. */
  readonly formats?: readonly ImageFormat[];
}

/**
 * The Image section's title with its outputs (the `export-output` parts' labels after the image's): "Image", "Image &
 * animation".
 */
export function outputsTitle(labels: readonly string[]): string {
  return ['Image', ...labels.map((l) => l.toLowerCase())].join(' & ');
}

/** A preview's picture: raw RGBA. */
export interface PreviewImage {
  readonly data: Uint8Array;
  readonly width: number;
  readonly height: number;
  readonly transparent: boolean;
}

/** A PNG as a `data:` URL. */
export function pngDataUrl(png: Uint8Array): string {
  let bin = '';
  for (let i = 0; i < png.length; i += 0x8000) bin += String.fromCharCode(...png.subarray(i, i + 0x8000));
  return `data:image/png;base64,${btoa(bin)}`;
}

/** A state's changes after its current value. */
function changes<T>(s: ReadonlyState<T>, f: (v: T) => void): { unsubscribe(): void } {
  let first = true;
  return s.subscribe((v) => {
    if (first) first = false;
    else f(v);
  });
}

const isPlan = (p: unknown): p is ExportPlan => !!p && typeof p === 'object' && 'width' in p && !('refused' in p);

/** The Image section (viewer › Export › Image & animation). */
export class ExportImageModel {
  /** The section's output: `image`, or an `export-output` part's id (the Image | Animation switch). */
  readonly mode = new State<string>('image');
  readonly resolution = new State<Resolution>('viewport');
  readonly custom = new State({ width: 1920, height: 1080 });
  readonly print = new State<PrintSize>({ width: 180, height: 120, unit: 'mm', dpi: 300 });
  readonly format = new State<ImageFormat>('png');
  readonly quality = new State(0.9);
  readonly transparent = new State(false);
  readonly axes = new State(false);
  readonly scale = new State(false);
  readonly legend = new State(false);
  readonly name = new State('');
  /** v5's path tracer options, sent with the look's illumination on. */
  readonly illumination = new State({ extraIterations: 1, targetIterationTimeMs: 300 });
  /** v5's Auto-crop: the render's own content box; on for a new export (the author's default, viewer › Export). */
  readonly autoCrop = new State(true);
  /** A box drawn on the preview; none: the whole frame. */
  readonly crop = new State<CropBox | undefined>(undefined);

  readonly request: ReadonlyState<ImageRequest>;
  /** The request resolved (`export.image`'s rules): the plan, or the refusal's words. */
  readonly plan: ReadonlyState<ExportPlan | { refused: string }>;
  /** Why Download cannot run now (the plan's refusal, the command's `when`), or none. */
  readonly reason: ReadonlyState<string | undefined>;
  /** The footer's line: "867 × 1290 px · PNG". */
  readonly output: ReadonlyState<string>;
  readonly #blocked = new State<string | undefined>(undefined);
  readonly #lit: ReadonlyState<boolean>;
  /** The preview's state: the plugin's export model's (`idle`, `rendering`, `settled`, `stale`). */
  readonly preview: ReadonlyState<ExportPreview>;
  /** The PNG to copy by hand where the clipboard takes no image (v5's fallback, EC-192); none once dismissed. */
  readonly copyFallback = new State<Uint8Array | undefined>(undefined);
  /** The preview's last picture (raw RGBA at the preview's size). */
  readonly previewImage = new State<PreviewImage | undefined>(undefined);
  /** Auto-crop's box, claimed only once the preview settled (EC-195); none meanwhile. */
  readonly autoBox: ReadonlyState<CropBox | undefined>;
  readonly #exp: StructPlugin['models']['export'];
  readonly #subs: { unsubscribe(): void }[] = [];
  readonly #options: Required<ExportImageOptions>;
  /** Bumped by every change of what the preview shows: a render that saw an older one ends stale. */
  #version = 0;
  #running: Promise<void> | undefined;
  #pending = false;
  #timer: ReturnType<typeof setTimeout> | undefined;
  /** The options as one form: its edits write the states above (a unit's change converts the print size). */
  readonly form: ParamsFormModel<typeof ImageParams>;

  constructor(
    private readonly plugin: StructPlugin,
    private readonly ports: ExportPorts,
    options: ExportImageOptions = {},
  ) {
    this.#options = {
      maxWaitMs: options.maxWaitMs ?? 2000,
      previewPx: options.previewPx ?? 320,
      debounceMs: options.debounceMs ?? 300,
      formats: options.formats ?? ['png', 'jpeg', 'webp'],
    };
    // the look's illumination on: the path tracer's options go with the request
    const lookState = (plugin.models as { canvas?: { look(v: string): ReadonlyState<CanvasLook> } }).canvas?.look(
      'main',
    );
    this.#lit = lookState ? derive(lookState, (l) => !!l.illumination?.on) : new State(false);
    const params = imageParams(options.formats ?? ['png', 'jpeg', 'webp']);
    this.form = new ParamsFormModel(params, PD.getDefaultValues(params), {
      onChange: (v, changed) => this.#fromForm(v, changed),
    });
    this.request = derive(
      {
        resolution: this.resolution,
        custom: this.custom,
        print: this.print,
        format: this.format,
        quality: this.quality,
        transparent: this.transparent,
        axes: this.axes,
        scale: this.scale,
        legend: this.legend,
        autoCrop: this.autoCrop,
        crop: this.crop,
        illumination: this.illumination,
        lit: this.#lit,
      },
      (v) => {
        const size: ImageRequest['size'] =
          v.resolution === 'custom'
            ? { ...v.custom, unit: 'px' }
            : v.resolution === 'print'
              ? { width: v.print.width, height: v.print.height, unit: v.print.unit, dpi: v.print.dpi }
              : v.resolution;
        const overlays = {
          ...(v.axes ? { axes: true } : {}),
          ...(v.scale ? { scale: true } : {}),
          ...(v.legend ? { legend: true } : {}),
        };
        return {
          size,
          format: v.format,
          ...(v.format !== 'png' ? { quality: v.quality } : {}),
          ...(v.transparent && v.format !== 'jpeg' ? { transparent: true } : {}),
          ...(Object.keys(overlays).length ? { overlays } : {}),
          ...(v.autoCrop ? { crop: 'auto' as const } : v.crop ? { crop: { ...v.crop } } : {}),
          ...(v.lit ? { illumination: { ...v.illumination } } : {}),
        };
      },
    );
    const exp = plugin.models.export;
    // the view's edits are the plugin's export model's (plugin › Canvas › Export): its plan follows the request, the
    // look and the view's size, its preview's state is this view's
    this.#exp = exp;
    // the request is whole and `edit` merges: an option the request leaves out (a crop reset, Transparent off) is
    // cleared, never the last view's left in the plugin's request
    // the plugin's output: the image, or another output's (an `export-output` part's: its animation)
    const whole = (r: ImageRequest) => ({
      ...cleared,
      ...r,
      output: this.mode.value === 'image' ? ('image' as const) : ('animation' as const),
    });
    exp.edit(whole(this.request.value));
    this.#subs.push(changes(this.request, (r) => this.#edited(() => exp.edit(whole(r)))));
    this.plan = derive(exp.plan, (p) => {
      const q = p ?? exp.resolve(this.request.value);
      return 'refused' in q ? { refused: q.refused } : q;
    });
    this.preview = exp.preview;
    // what the preview shows changes with the look and the camera too: a settled preview goes stale (EC-195)
    const look = (plugin.models as { canvas?: { look(view: string): ReadonlyState<unknown> } }).canvas?.look('main');
    const camera = (plugin.models as { camera?: { view(id: string): ReadonlyState<unknown> } }).camera?.view('main');
    for (const s of [look, camera, exp.plan]) if (s) this.#subs.push(changes(s, () => this.#edited()));
    // the image's block (no view, the lane busy) asked again when a view attaches or goes, and with the context
    this.#subs.push(changes(plugin.views, () => void this.check()));
    // Auto-crop claims a box only from a settled preview (EC-195): the render's own content box, as the preview shows it
    this.autoBox = derive([this.autoCrop, exp.preview, this.previewImage], (auto, state, img) =>
      auto && state === 'settled' && img ? this.#contentCrop(img, 0) : undefined,
    );
    this.reason = derive([this.plan, this.#blocked], (p, blocked) => ('refused' in p ? p.refused : blocked));
    this.output = derive([this.plan, this.format, this.autoCrop, this.crop], (p, f, auto, crop) => {
      if (!isPlan(p)) return p.refused;
      const w = crop && !auto ? Math.round(p.width * crop.width) : p.width;
      const h = crop && !auto ? Math.round(p.height * crop.height) : p.height;
      const fmt = Formats.find(([v]) => v === f)?.[1] ?? f;
      return `${auto ? 'up to ' : ''}${w} × ${h} px · ${fmt}${p.tiles > 1 ? ` · ${p.tiles} tiles` : ''}`;
    });
  }

  /** A change of what the preview shows: an edit's (`edit`), the look's, the camera's, the plan's. */
  #edited(edit?: () => void) {
    this.#version++;
    edit?.();
    if (this.#exp.preview.value === 'settled') this.#exp.setPreview('stale');
    // mid-render: once more after it (the render in flight saw the older one)
    if (this.#running) this.#pending = true;
    if (this.#watching) this.#schedule();
  }

  #watching = false;

  /** The preview kept current: again `debounceMs` after what it shows changed (the view's while it is shown). */
  watch(): () => void {
    this.#watching = true;
    this.#schedule();
    return () => {
      this.#watching = false;
      if (this.#timer) clearTimeout(this.#timer);
      this.#timer = undefined;
    };
  }

  #schedule() {
    if (this.#timer) clearTimeout(this.#timer);
    this.#timer = setTimeout(() => {
      this.#timer = undefined;
      void this.renderPreview();
    }, this.#options.debounceMs);
  }

  /**
   * The preview through the one image path (`export.image`, raw RGBA at `previewPx` on its long side): `rendering`,
   * then `settled`, or `stale` when what it shows changed meanwhile. Asked again while one renders, it renders once more
   * after it (a pending flag: the change that arrived mid-render is shown); resolves when the last is done. Nothing
   * without a view.
   */
  renderPreview(): Promise<void> {
    if (this.#running) {
      this.#pending = true;
      return this.#running;
    }
    const loop = async () => {
      try {
        do {
          this.#pending = false;
          await this.#renderOnce();
        } while (this.#pending);
      } finally {
        this.#running = undefined;
      }
    };
    this.#running = loop();
    return this.#running;
  }

  async #renderOnce(): Promise<void> {
    const plan = this.plan.value;
    if (!isPlan(plan) || !this.plugin.views.value.length || !this.plugin.commands.get('export.image')) return;
    const version = this.#version;
    const k = this.#options.previewPx / Math.max(plan.width, plan.height);
    const width = Math.max(32, Math.round(plan.width * k));
    const height = Math.max(32, Math.round(plan.height * k));
    const transparent = this.request.value.transparent;
    this.#exp.setPreview('rendering');
    const r = await this.plugin.commands.run(
      'export.image',
      { size: { width, height }, format: 'rgba', ...(transparent ? { transparent } : {}) },
      // not a person's task (viewer › Export › Image): no status message, no task, nothing held
      { origin: 'person', quiet: true },
    );
    if (r.ok) this.previewImage.set({ data: r.value as Uint8Array, width, height, transparent: !!transparent });
    this.#exp.setPreview(r.ok && version === this.#version ? 'settled' : 'stale');
  }

  /** Resolves true once the preview is settled, false after `ms` (asking for a render when none runs). */
  settled(ms = this.#options.maxWaitMs): Promise<boolean> {
    if (this.#exp.preview.value === 'settled') return Promise.resolve(true);
    void this.renderPreview();
    return new Promise((resolve) => {
      let sub: { unsubscribe(): void } | undefined;
      const done = (ok: boolean) => {
        clearTimeout(timer);
        sub?.unsubscribe();
        resolve(ok);
      };
      const timer = setTimeout(() => done(false), ms);
      sub = changes(this.#exp.preview, (p) => p === 'settled' && done(true));
    });
  }

  /** The content box of a preview as a crop (fractions), grown by `padding` of its size a side. */
  #contentCrop(img: PreviewImage, padding: number): CropBox {
    const look = (this.plugin.models as { canvas?: { look(v: string): ReadonlyState<CanvasLook> } }).canvas?.look(
      'main',
    ).value;
    const r = contentBox(img.data, img.width, img.height, look?.background.color ?? 0, img.transparent);
    const px = r.width * padding;
    const py = r.height * padding;
    const x0 = Math.max(0, r.x - px);
    const y0 = Math.max(0, r.y - py);
    const x1 = Math.min(img.width, r.x + r.width + px);
    const y1 = Math.min(img.height, r.y + r.height + py);
    return { x: x0 / img.width, y: y0 / img.height, width: (x1 - x0) / img.width, height: (y1 - y0) / img.height };
  }

  dispose() {
    if (this.#timer) clearTimeout(this.#timer);
    this.#watching = false;
    for (const s of this.#subs.splice(0)) s.unsubscribe();
  }

  /**
   * The print size's unit: the numbers converted, the paper the same. The exact size is held (`print`), the form shows
   * it rounded: switching back and forth keeps the pixels.
   */
  setUnit(unit: PrintUnit) {
    this.print.set(convertPrint(this.print.value, unit));
    const p = shownPrint(this.print.value);
    this.form.load({ ...this.form.values.value, unit, printWidth: p.width, printHeight: p.height });
  }

  #fromForm(v: ImageValues, changed: string) {
    if (changed === 'unit') return this.setUnit(v.unit);
    this.resolution.set(v.resolution);
    this.custom.set({ width: v.width, height: v.height });
    // the exact size kept unless the person typed a side (the form's numbers are rounded)
    const was = this.print.value;
    this.print.set({
      width: changed === 'printWidth' ? v.printWidth : was.width,
      height: changed === 'printHeight' ? v.printHeight : was.height,
      unit: v.unit,
      dpi: v.dpi,
    });
    this.format.set(v.format);
    this.quality.set(v.quality);
    this.transparent.set(v.transparent);
    this.axes.set(v.axes);
    this.scale.set(v.scale);
    this.legend.set(v.legend);
    this.name.set(v.name);
    this.illumination.set({ extraIterations: v.extraIterations, targetIterationTimeMs: v.targetIterationTimeMs });
  }

  /** The smallest crop a side, as fractions of the frame: `config.export.crop.minPx` of its pixels. */
  #minCrop(): { x: number; y: number } {
    const p = this.plan.value;
    const minPx = this.plugin.config.export.crop.minPx;
    return isPlan(p) ? { x: Math.min(1, minPx / p.width), y: Math.min(1, minPx / p.height) } : { x: 0.02, y: 0.02 };
  }

  /** The frame's pixels a side (the plan's), for a key's step. */
  #frame(): { width: number; height: number } {
    const p = this.plan.value;
    return isPlan(p) ? p : { width: 100, height: 100 };
  }

  setCrop(box: CropBox | undefined) {
    const c = box && clampCrop(box, this.#minCrop());
    batch(() => {
      this.autoCrop.set(false);
      this.crop.set(c);
    });
  }

  /**
   * Reset crop: back to Auto-crop, a new export's default (the whole frame is Auto-crop off, its own toggle); a drawn box
   * dropped.
   */
  resetCrop() {
    batch(() => {
      this.crop.set(undefined);
      this.autoCrop.set(true);
    });
  }

  /**
   * v5's Crop: once, the settled preview's content box with a tenth of its size around it (v5's padding), then a box
   * like a drawn one (moved, resized). Waits for the preview to settle (`maxWaitMs`); none without a picture.
   */
  async cropToContent(): Promise<boolean> {
    await this.settled();
    const img = this.previewImage.value;
    if (!img) return false;
    this.setCrop(this.#contentCrop(img, 0.1));
    return true;
  }

  /** The crop moved by frame pixels (the arrows: 1, Shift 10). */
  nudge(dxPx: number, dyPx: number) {
    const c = this.crop.value;
    const f = this.#frame();
    if (c) this.crop.set(clampCrop({ ...c, x: c.x + dxPx / f.width, y: c.y + dyPx / f.height }, this.#minCrop()));
  }

  /** The crop's right and bottom edges moved by frame pixels, its top-left corner kept (Alt+arrows). */
  resizeCrop(dwPx: number, dhPx: number) {
    const c = this.crop.value;
    if (!c) return;
    const f = this.#frame();
    this.crop.set(dragCrop(c, 'se', dwPx / f.width, dhPx / f.height, this.#minCrop()));
  }

  /**
   * The box shown on the preview: Auto-crop's once claimed (a settled preview's), else the drawn one; none while Auto
   * waits for its preview, nor with the whole frame.
   */
  shownCrop(): CropBox | undefined {
    return this.autoCrop.value ? this.autoBox.value : this.crop.value;
  }

  /**
   * A drag on the preview from `from` (the box shown when it started) by a handle, `dx`, `dy` fractions of the frame:
   * an edge or a corner resizes, `move` moves. The box is then a drawn one: Auto-crop off (one state for the crop).
   */
  dragCrop(from: CropBox, handle: CropHandle, dx: number, dy: number) {
    const box = dragCrop(from, handle, dx, dy, this.#minCrop());
    batch(() => {
      this.autoCrop.set(false);
      this.crop.set(box);
    });
  }

  /** Asks the command (its dry run) whether it can run now: what the footer greys Download with. */
  async check(): Promise<string | undefined> {
    const r = await this.plugin.commands.run('export.image', this.request.value, { dryRun: true });
    this.#blocked.set(r.ok ? undefined : r.message);
    return this.reason.value;
  }

  /** The file's name: the Name, else `molstar-image`, with the format's extension. */
  fileName(): string {
    const base = this.name.value.trim().replace(/[\\/:*?"<>|]+/g, '-') || 'molstar-image';
    return `${base}.${this.format.value === 'jpeg' ? 'jpg' : this.format.value}`;
  }

  /** Renders through `export.image` (the one image path). */
  async render(request: ImageRequest = this.request.value): Promise<Uint8Array> {
    const r = await this.plugin.commands.run('export.image', request, { origin: 'person' });
    if (!r.ok) throw new Error(r.message);
    const data = r.value as Blob | Uint8Array;
    return data instanceof Uint8Array ? data : new Uint8Array(await data.arrayBuffer());
  }

  /** Downloads the image; with Auto-crop, after the preview settles (up to `maxWaitMs`; then the render crops itself). */
  async download(): Promise<string> {
    if (this.autoCrop.value) await this.settled();
    const bytes = await this.render();
    const name = this.fileName();
    await this.ports.save({ name, bytes, type: `image/${this.format.value}` });
    return `Saved ${name}`;
  }

  /**
   * Copies the image as PNG (the clipboard's format): the port's item is made before anything is awaited (the person's
   * gesture still open: Safari), with the render as its promise. Without a clipboard for images, or when the write is
   * refused, the PNG is shown to copy by hand (`copyFallback`, v5's; EC-192).
   */
  copy(): Promise<string> {
    const png = this.render({ ...this.request.value, format: 'png' });
    const byHand = (bytes: Uint8Array) => {
      this.copyFallback.set(bytes);
      return 'No clipboard for images here: copy the image shown, or Download';
    };
    if (!this.ports.copyImage) return png.then(byHand);
    const blob = png.then((b) => new Blob([b as BlobPart], { type: 'image/png' }));
    return this.ports.copyImage(blob).then(
      () => 'Copied the image',
      // refused (no permission, not focused): the image by hand, when it rendered
      () => png.then(byHand),
    );
  }
}

/** The camera's facts (viewer › Export › Camera), v5's rows: read-only, live. */
export interface CameraFacts {
  readonly rows: readonly (readonly [string, string])[];
  /** MolViewSpec's camera: the position normalized by the field of view (v5's "Copy MVS JSON"). */
  readonly mvs: string;
}

type Cam = {
  position: readonly number[];
  target: readonly number[];
  up: readonly number[];
  fov: number;
  projection: 'perspective' | 'orthographic';
  radius: number;
};

const r2 = (v: number) => Math.round(v * 100) / 100;
const list = (v: ArrayLike<number>) => Array.from(v, r2).join(', ');

export function cameraFacts(c: Cam): CameraFacts {
  const target = Vec3.ofArray(c.target as number[]);
  const position = Vec3.ofArray(c.position as number[]);
  const fovNorm = fovNormalizedCameraPosition(target, position, c.projection, (c.fov * Math.PI) / 180);
  const direction = Vec3.normalize(Vec3(), Vec3.sub(Vec3(), target, position));
  const json = (v: ArrayLike<number>) => `[${list(v)}]`;
  return {
    rows: [
      ['Position', list(position)],
      ['FoV norm. position', list(fovNorm)],
      ['Target', list(target)],
      ['Direction', list(direction)],
      ['Up', list(c.up)],
      ['Distance', `${r2(Vec3.distance(position, target))} Å`],
      ['Radius', `${r2(c.radius)} Å`],
      ['Field of view', `${r2(c.fov)}° (${c.projection})`],
    ],
    mvs: `{\n  "position": ${json(fovNorm)},\n  "target": ${json(target)},\n  "up": ${json(c.up)}\n}`,
  };
}

const Vec3Keys = ['position', 'target', 'up'] as const;

/**
 * A viewport file's camera, checked before `camera.set` (a file is untrusted): position, target and up three finite
 * numbers each; fov, radius, near and far finite numbers; the projection perspective or orthographic; nothing else
 * taken. Else why not.
 */
export function viewportOf(json: unknown): Record<string, unknown> | string {
  if (!json || typeof json !== 'object' || Array.isArray(json)) return 'not a camera';
  const o = json as Record<string, unknown>;
  const out: Record<string, unknown> = {};
  for (const k of Vec3Keys) {
    const v = o[k];
    if (!Array.isArray(v) || v.length !== 3 || !v.every((x) => typeof x === 'number' && Number.isFinite(x)))
      return `${k} is not three numbers`;
    out[k] = [v[0], v[1], v[2]];
  }
  for (const k of ['fov', 'radius', 'near', 'far'] as const) {
    if (o[k] === undefined) continue;
    if (typeof o[k] !== 'number' || !Number.isFinite(o[k])) return `${k} is not a number`;
    out[k] = o[k];
  }
  if (o.projection !== undefined) {
    if (o.projection !== 'perspective' && o.projection !== 'orthographic') return 'an unknown projection';
    out.projection = o.projection;
  }
  return out;
}

/** The other sections' actions: each a command, its file to the save port. */
/**
 * What a saved session holds (v5's Save options, `session.save`'s `include` and its root): the levels, all by default
 * (v5's canvas3d and interactivity are the scene's, its camera the camera's); v5's image (a thumbnail of the view) and
 * durationInMs (the step's duration).
 */
export const SessionParams = {
  include: PD.MultiSelect<SessionLevel>(
    ['data', 'scene', 'behaviors', 'sequences', 'selections', 'camera'],
    [
      ['data', 'Data'],
      ['scene', 'Scene (look, interactivity)'],
      ['behaviors', 'Behaviors'],
      ['sequences', 'Sequences'],
      ['selections', 'Selections'],
      ['camera', 'Camera'],
    ],
    { label: 'Include', description: 'What of the scene goes into the file' },
  ),
  thumbnail: PD.Boolean(true, { label: 'Thumbnail', description: 'A picture of the view in the file (v5’s image)' }),
  durationMs: PD.Numeric(
    1500,
    { min: 0, max: 600_000, step: 100 },
    { label: 'Duration (ms)', description: 'How long it shows as a step of a story (v5’s durationInMs)' },
  ),
};

export class ExportFilesModel {
  readonly sessionName = new State('');
  readonly session = new ParamsFormModel(SessionParams, PD.getDefaultValues(SessionParams));
  readonly uploadName = new State('');
  readonly uploadDescription = new State('');
  readonly modelFormat = new State<'mmcif' | 'bcif'>('mmcif');
  readonly modelSelection = new State(false);
  /** Geometry's format (the geo-export extension's `export.geometry`, where composed). */
  readonly geometryFormat = new State<'glb' | 'stl' | 'obj' | 'usdz'>('glb');

  constructor(
    private readonly plugin: StructPlugin,
    private readonly ports: ExportPorts,
  ) {}

  /** Why a command cannot run now (its `when`, the manager's `describe`), or none. */
  reason(id: string): string | undefined {
    const d = this.plugin.commands.describe(id);
    if (!d) return 'Not in this viewer';
    return d.available ? undefined : d.reason;
  }

  /**
   * `reason`, live: asked again with each change of what the commands' `when`s read: the commands' context, the scene's
   * roots (a load, a clear), the views (one attached), the runs (the lane busy). The footer greys by it.
   */
  reasonOf(id: string): ReadonlyState<string | undefined> {
    const { commands, models, views } = this.plugin;
    return derive([commands.context, models.scene.roots, views, commands.runs] as const, () => this.reason(id));
  }

  async #save(r: StructResult<StructFile>): Promise<string> {
    if (!r.ok) return r.message;
    const file = r.value!;
    await this.ports.save(file);
    return `Saved ${file.name}`;
  }

  /**
   * The session (an archive: the scene with its data) or the state (a tree: how to build it again), with v5's Save
   * options: the thumbnail (the view through `export.image`, 256 px on its long side; none without a view) and the
   * duration.
   */
  async saveSession(form: 'archive' | 'tree') {
    const title = this.sessionName.value.trim();
    const v = this.session.values.value;
    const thumbnail = v.thumbnail ? await this.#thumbnail() : undefined;
    return this.#save(
      await this.plugin.commands.run(
        'session.save',
        {
          form,
          include: v.include,
          durationMs: v.durationMs,
          ...(title ? { title } : {}),
          ...(thumbnail ? { thumbnail } : {}),
        },
        { origin: 'person' },
      ),
    );
  }

  /** The view as a small PNG data URL (v5's image), through the one image path; none without a view. */
  async #thumbnail(): Promise<string | undefined> {
    const view = this.plugin.views.value[0];
    if (!view || !this.plugin.commands.get('export.image')) return undefined;
    const [w, h] = view.size.value;
    const k = 256 / Math.max(w, h, 1);
    const r = await this.plugin.commands.run(
      'export.image',
      {
        size: { width: Math.max(32, Math.round(w * k)), height: Math.max(32, Math.round(h * k)) },
        format: 'png',
      },
      { quiet: true },
    );
    if (!r.ok || !(r.value instanceof Uint8Array)) return undefined;
    return pngDataUrl(r.value);
  }

  async upload(): Promise<string> {
    const r = await this.plugin.commands.run(
      'session.upload',
      { name: this.uploadName.value, description: this.uploadDescription.value },
      { origin: 'person' },
    );
    return r.ok ? `Uploaded the state: ${(r.value as { url: string }).url}` : r.message;
  }

  /** What the canvas shows as a 3D file (`export.geometry`: GLB, STL, OBJ, USDZ). */
  async exportGeometry() {
    // an extension's command: not in the plugin's typed table (the viewer does not depend on the extension)
    const commands = this.plugin.commands as unknown as {
      run(id: string, args: object, options: object): Promise<StructResult<StructFile>>;
    };
    return this.#save(
      await commands.run('export.geometry', { format: this.geometryFormat.value }, { origin: 'person' }),
    );
  }

  async exportModels() {
    return this.#save(
      await this.plugin.commands.run(
        'export.models',
        { format: this.modelFormat.value, selection: this.modelSelection.value },
        { origin: 'person' },
      ),
    );
  }

  /** The viewport's camera as a file (v5's Save viewport state), and back. */
  async saveViewport(): Promise<string> {
    const r = await this.plugin.commands.run('camera.snapshot', {});
    if (!r.ok) return r.message;
    const name = 'molstar-viewport.json';
    await this.ports.save({
      name,
      bytes: new TextEncoder().encode(JSON.stringify(r.value, null, 2)),
      type: 'application/json',
    });
    return `Saved ${name}`;
  }

  async loadViewport(text: string): Promise<string> {
    let json: unknown;
    try {
      json = JSON.parse(text);
    } catch {
      return 'Not a viewport file (JSON)';
    }
    const camera = viewportOf(json);
    if (typeof camera === 'string') return `Not a viewport file: ${camera}`;
    const r = await this.plugin.commands.run('camera.set', { camera: camera as never }, { origin: 'person' });
    return r.ok ? 'Loaded the viewport' : r.message;
  }

  async copyCamera(mvs: string): Promise<string> {
    if (!this.ports.copyText) return 'No clipboard here';
    await this.ports.copyText(mvs);
    return 'Copied the camera as MolViewSpec JSON';
  }
}
