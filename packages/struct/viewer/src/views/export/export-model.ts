/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Export view's models (viewer › Export), DOM-free: the image's options as v5's screenshot and the design have them
// (Resolution, Format, Transparent, Axes, Scale, Legend, Name, the crop), resolved by `export.image`'s rules (the plugin's
// `models.export`) and run through it; the camera's facts; the session, the state, the upload and the models as
// their commands. What saves a file and what copies are ports (the view's: a download, the clipboard).

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { fovNormalizedCameraPosition } from '@molstar/core/util/camera';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import type { SessionLevel, StructFile, StructPlugin, StructResult } from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';
import type { ExportPlan, ImageRequest } from '@molstar/struct-plugin/features/export/plan';

/** What the view lends the models: saving a file, copying an image or text. */
export interface ExportPorts {
  save(file: StructFile): Promise<void> | void;
  /** Copies a PNG; none where the page has no clipboard for images ("Download instead"). */
  copyImage?(bytes: Uint8Array): Promise<void>;
  copyText?(text: string): Promise<void>;
}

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

/** A crop kept inside the frame, at least `min` of it a side. */
export function clampCrop(c: CropBox, min = 0.02): CropBox {
  const width = Math.min(1, Math.max(min, c.width));
  const height = Math.min(1, Math.max(min, c.height));
  return {
    x: Math.min(1 - width, Math.max(0, c.x)),
    y: Math.min(1 - height, Math.max(0, c.y)),
    width,
    height,
  };
}

/**
 * The image's options as one form (v5's screenshot params, the design's order): Resolution with its Custom and Print
 * rows shown for their case, Format and its quality, Transparent, Axes, Scale, Legend, Name.
 */
export const ImageParams = {
  resolution: PD.Select<Resolution>('viewport', Resolutions as [Resolution, string][], { label: 'Resolution' }),
  width: PD.Numeric(
    1920,
    { min: 16, max: 16384, step: 1 },
    { label: 'Width (px)', hideIf: (v: any) => v.resolution !== 'custom' },
  ),
  height: PD.Numeric(
    1080,
    { min: 16, max: 16384, step: 1 },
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
  dpi: PD.Numeric(300, { min: 36, max: 2400, step: 1 }, { label: 'DPI', hideIf: (v: any) => v.resolution !== 'print' }),
  format: PD.Select<ImageFormat>('png', Formats as [ImageFormat, string][], { label: 'Format' }),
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
};
export type ImageValues = PD.Values<typeof ImageParams>;

const isPlan = (p: unknown): p is ExportPlan => !!p && typeof p === 'object' && 'width' in p && !('refused' in p);

/** The Image section (viewer › Export › Image & animation). */
export class ExportImageModel {
  readonly mode = new State<'image' | 'animation'>('image');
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
  /** v5's Auto-crop: the render's own content box. */
  readonly autoCrop = new State(false);
  /** A box drawn on the preview; none: the whole frame. */
  readonly crop = new State<CropBox | undefined>(undefined);
  /** Animation offered only with an exporter for it composed (the video export's `video.export`). */
  readonly animation: boolean;

  readonly request: ReadonlyState<ImageRequest>;
  /** The request resolved (`export.image`'s rules): the plan, or the refusal's words. */
  readonly plan: ReadonlyState<ExportPlan | { refused: string }>;
  /** Why Download cannot run now (the plan's refusal, the command's `when`), or none. */
  readonly reason: ReadonlyState<string | undefined>;
  /** The footer's line: "867 × 1290 px · PNG". */
  readonly output: ReadonlyState<string>;
  readonly #blocked = new State<string | undefined>(undefined);
  /** The options as one form: its edits write the states above (a unit's change converts the print size). */
  readonly form: ParamsFormModel<typeof ImageParams>;

  constructor(
    private readonly plugin: StructPlugin,
    private readonly ports: ExportPorts,
  ) {
    this.animation = plugin.commands.get('video.export') !== undefined;
    this.form = new ParamsFormModel(ImageParams, PD.getDefaultValues(ImageParams), {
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
        };
      },
    );
    const exp = plugin.models.export;
    this.plan = derive(this.request, (r) => {
      const p = exp.resolve(r);
      return 'refused' in p ? { refused: p.refused } : p;
    });
    this.reason = derive([this.plan, this.#blocked], (p, blocked) => ('refused' in p ? p.refused : blocked));
    this.output = derive([this.plan, this.format, this.autoCrop, this.crop], (p, f, auto, crop) => {
      if (!isPlan(p)) return p.refused;
      const w = crop && !auto ? Math.round(p.width * crop.width) : p.width;
      const h = crop && !auto ? Math.round(p.height * crop.height) : p.height;
      const fmt = Formats.find(([v]) => v === f)?.[1] ?? f;
      return `${auto ? 'up to ' : ''}${w} × ${h} px · ${fmt}${p.tiles > 1 ? ` · ${p.tiles} tiles` : ''}`;
    });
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
  }

  setCrop(box: CropBox | undefined) {
    this.autoCrop.set(false);
    this.crop.set(box && clampCrop(box));
  }

  /** The crop moved by a step (keys on the preview: a hundredth). */
  nudge(dx: number, dy: number) {
    const c = this.crop.value;
    if (c) this.crop.set(clampCrop({ ...c, x: c.x + dx, y: c.y + dy }));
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

  async download(): Promise<string> {
    const bytes = await this.render();
    const name = this.fileName();
    await this.ports.save({ name, bytes, type: `image/${this.format.value}` });
    return `Saved ${name}`;
  }

  /** Copies the image as PNG (the clipboard's format); without a clipboard, says to download instead. */
  async copy(): Promise<string> {
    if (!this.ports.copyImage) return 'No clipboard for images here: Download instead';
    const bytes = await this.render({ ...this.request.value, format: 'png' });
    await this.ports.copyImage(bytes);
    return 'Copied the image';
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

/** The other sections' actions: each a command, its file to the save port. */
/** What a saved session holds (v5's Save options, `session.save`'s `include`): its levels, all by default. */
export const SessionParams = {
  include: PD.MultiSelect<SessionLevel>(
    ['data', 'scene', 'behaviors', 'sequences', 'selections', 'camera'],
    [
      ['data', 'Data'],
      ['scene', 'Scene'],
      ['behaviors', 'Behaviors'],
      ['sequences', 'Sequences'],
      ['selections', 'Selections'],
      ['camera', 'Camera'],
    ],
    { label: 'Include', description: 'What of the scene goes into the file' },
  ),
};

export class ExportFilesModel {
  readonly sessionName = new State('');
  readonly session = new ParamsFormModel(SessionParams, PD.getDefaultValues(SessionParams));
  readonly uploadName = new State('');
  readonly uploadDescription = new State('');
  readonly modelFormat = new State<'mmcif' | 'bcif'>('mmcif');
  readonly modelSelection = new State(false);

  constructor(
    private readonly plugin: StructPlugin,
    private readonly ports: ExportPorts,
  ) {}

  /** Why a command cannot run now (its `when`), or none; the section's action greys with it. */
  reason(id: string): string | undefined {
    const c = this.plugin.commands.get(id);
    if (!c) return 'Not in this viewer';
    const w = c.when?.(this.plugin.commands.context.value as never) as unknown;
    if (w === undefined || w === true) return undefined;
    if (w === false) return 'Not now';
    return typeof w === 'string' ? w : (w as { message: string }).message;
  }

  async #save(r: StructResult<StructFile>): Promise<string> {
    if (!r.ok) return r.message;
    const file = r.value!;
    await this.ports.save(file);
    return `Saved ${file.name}`;
  }

  /** The session (an archive: the scene with its data) or the state (a tree: how to build it again). */
  async saveSession(form: 'archive' | 'tree') {
    const title = this.sessionName.value.trim();
    return this.#save(
      await this.plugin.commands.run(
        'session.save',
        { form, include: this.session.values.value.include, ...(title ? { title } : {}) },
        { origin: 'person' },
      ),
    );
  }

  async upload(): Promise<string> {
    const r = await this.plugin.commands.run(
      'session.upload',
      { name: this.uploadName.value, description: this.uploadDescription.value },
      { origin: 'person' },
    );
    return r.ok ? `Uploaded the state: ${(r.value as { url: string }).url}` : r.message;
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
    let camera: object;
    try {
      camera = JSON.parse(text) as object;
    } catch {
      return 'Not a viewport file (JSON)';
    }
    const r = await this.plugin.commands.run('camera.set', { camera: camera as never }, { origin: 'person' });
    return r.ok ? 'Loaded the viewport' : r.message;
  }

  async copyCamera(mvs: string): Promise<string> {
    if (!this.ports.copyText) return 'No clipboard here';
    await this.ports.copyText(mvs);
    return 'Copied the camera as MolViewSpec JSON';
  }
}
