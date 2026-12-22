/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The Export view's models (viewer › Export), DOM-free: the image's options as v5's screenshot and the design have them
// (Resolution, Format, Transparent, Axes, Scale, Legend, Name, the crop), resolved by `export.image`'s rules (the plugin's
// `models.export`) and run through it; the camera's facts; the session, the state and the models as
// their commands. What saves a file and what copies are ports (the view's: a download, the clipboard).

import { batch, derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import type { StructFile, StructPlugin } from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';
import type { ExportPreview } from '@molstar/struct-plugin/features/export/index';
import type { ExportPlan, ImageRequest } from '@molstar/struct-plugin/features/export/plan';
import { contentBox, drawnRegion, withMargin } from '@molstar/struct-plugin/features/export/render';
import type { CanvasLook } from '@molstar/struct-plugin/features/canvas/look';
import {
  clampCrop,
  FrameKeys,
  pickParams,
  type CropBox,
  type CropHandle,
  AllFormats,
  convertPrint,
  dragCrop,
  Formats,
  type ImageFormat,
  ImageParams,
  type ImageValues,
  imageParams,
  isJpeg,
  type PrintSize,
  type PrintUnit,
  type Resolution,
  shownPrint,
} from './image-options.js';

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
const cleared: Pick<
  ImageRequest,
  'crop' | 'transparent' | 'overlays' | 'quality' | 'headroom' | 'illumination' | 'guardBand'
> = {
  crop: undefined,
  transparent: undefined,
  overlays: undefined,
  quality: undefined,
  headroom: undefined,
  illumination: undefined,
  guardBand: undefined,
};

// the image's options, from their own module (`image-options.ts`)
export {
  type Resolution,
  Resolutions,
  type ImageFormat,
  Formats,
  AllFormats,
  isJpeg,
  type PrintUnit,
  type PrintSize,
  type CropBox,
  convertPrint,
  shownPrint,
  clampCrop,
  type CropHandle,
  CropHandles,
  dragCrop,
  imageParams,
  ImageParams,
  type ImageValues,
} from './image-options.js';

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

/** A state's changes after its current value. */
function changes<T>(s: ReadonlyState<T>, f: (v: T) => void): { unsubscribe(): void } {
  let first = true;
  return s.subscribe((v) => {
    if (first) first = false;
    else f(v);
  });
}

const isPlan = (p: unknown): p is ExportPlan => !!p && typeof p === 'object' && 'width' in p && !('refused' in p);

/** A crop this close to the frame's edges is the whole frame (v5's `isFullFrame`, 1e-5). */
const Eps = 1e-5;

/** The Image section (viewer › Export › Image & animation). */
export class ExportImageModel {
  /** The section's output: `image`, or an `export-output` part's id (the Image | Animation switch). */
  readonly mode = new State<string>('image');
  readonly resolution = new State<Resolution>('viewport');
  readonly custom = new State({ width: 1920, height: 1080 });
  readonly print = new State<PrintSize>({ width: 180, height: 120, unit: 'mm', dpi: 300 });
  readonly format = new State<ImageFormat>('png');
  readonly quality = new State(0.9);
  /** JPEG HDR's headroom (v5's 4). */
  readonly headroom = new State(4);
  readonly transparent = new State(false);
  readonly axes = new State(false);
  readonly scale = new State(false);
  readonly legend = new State(false);
  readonly name = new State('');
  /** v5's path tracer option, sent with the look's illumination on. */
  readonly illumination = new State({ extraIterations: 1 });
  /** The frame rendered past its edges (`ImageRequest.guardBand`): first the config's, sent where it differs. */
  readonly guardBand: State<boolean>;
  /**
   * v5's Auto-crop switch: on, every render crops to its content (the box shown follows it); on for a new export (the
   * author's default, viewer › Export). Set through `setAutoCrop`.
   */
  readonly autoCrop = new State(true);
  /** Auto-crop off: the box (Crop's, a drag's); none: the whole frame. */
  readonly crop = new State<CropBox | undefined>(undefined);
  /** The crop's Expand: frame pixels added on each side of Auto-crop's box or a drawn one (0), inside the frame. */
  readonly expand = new State(0);
  /** A manual box, not the whole frame: Auto-crop off and a box (v5's `!auto && !isFullFrame`: Reset crop shows). */
  readonly cropped: ReadonlyState<boolean>;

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
  /**
   * The region encoded where it is not the box shown (the one the person moves): the box with its Expand, or another
   * output's region (`models.export.region`: an animation's drawn crop made even, its fitted Auto-crop); none where
   * they are the same. The preview outlines it.
   */
  readonly encoded: ReadonlyState<CropBox | undefined>;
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
  /**
   * The shared frame's rows of `form` (Resolution, Axes, Scale, Legend: viewer › Export, Outputs), drawn for every
   * output; and the image's own rows (Format, Transparent, Name, …). Each a view of `form`: an edit is `form`'s.
   */
  readonly frameForm: ParamsFormModel;
  readonly imageForm: ParamsFormModel;

  constructor(
    private readonly plugin: StructPlugin,
    private readonly ports: ExportPorts,
    options: ExportImageOptions = {},
  ) {
    this.#options = {
      maxWaitMs: options.maxWaitMs ?? 2000,
      previewPx: options.previewPx ?? 320,
      debounceMs: options.debounceMs ?? 300,
      formats: options.formats ?? AllFormats,
    };
    // the look's illumination on: the path tracer's options go with the request
    const lookState = (plugin.models as { canvas?: { look(v: string): ReadonlyState<CanvasLook> } }).canvas?.look(
      'main',
    );
    this.#lit = lookState ? derive(lookState, (l) => !!l.illumination?.on) : new State(false);
    const params = imageParams(options.formats ?? AllFormats);
    const banded = plugin.config.export.image.guardBand === 'auto';
    this.guardBand = new State(banded);
    this.form = new ParamsFormModel(
      params,
      { ...PD.getDefaultValues(params), guardBand: banded },
      {
        onChange: (v, changed) => this.#fromForm(v, changed),
      },
    );
    const part = (except: boolean) => {
      const sub = pickParams(params, FrameKeys, except);
      const pick = (v: Record<string, unknown>) => Object.fromEntries(Object.keys(sub).map((k) => [k, v[k]]));
      const form: ParamsFormModel = new ParamsFormModel(sub, pick(this.form.values.value), {
        onChange: (v, changed) => this.form.set(changed as keyof typeof params & string, v[changed] as never),
      });
      this.#subs.push(this.form.values.subscribe((v) => form.load(pick(v))));
      return form;
    };
    this.frameForm = part(false);
    this.imageForm = part(true);
    this.request = derive(
      {
        resolution: this.resolution,
        custom: this.custom,
        print: this.print,
        format: this.format,
        quality: this.quality,
        headroom: this.headroom,
        transparent: this.transparent,
        axes: this.axes,
        scale: this.scale,
        legend: this.legend,
        autoCrop: this.autoCrop,
        crop: this.crop,
        expand: this.expand,
        illumination: this.illumination,
        lit: this.#lit,
        guardBand: this.guardBand,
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
          ...(v.format === 'jpeg-hdr' ? { headroom: v.headroom } : {}),
          ...(v.transparent && !isJpeg(v.format) ? { transparent: true } : {}),
          ...(Object.keys(overlays).length ? { overlays } : {}),
          // the crop's Expand on its box (none without a crop: the whole frame)
          ...(v.autoCrop
            ? { crop: v.expand ? { auto: true as const, expand: v.expand } : ('auto' as const) }
            : v.crop
              ? { crop: { ...v.crop, ...(v.expand ? { expand: v.expand } : {}) } }
              : {}),
          ...(v.lit ? { illumination: { ...v.illumination } } : {}),
          ...(v.guardBand !== banded ? { guardBand: v.guardBand ? ('auto' as const) : ('off' as const) } : {}),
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
    // the output picked is the plugin's request's too; another output's region goes (the picked one writes its own)
    this.#subs.push(
      changes(this.mode, () => {
        exp.setRegion(undefined);
        exp.edit({ output: whole(this.request.value).output });
      }),
    );
    this.plan = derive(exp.plan, (p) => {
      const q = p ?? exp.resolve(this.request.value);
      return 'refused' in q ? { refused: q.refused } : q;
    });
    this.preview = exp.preview;
    // what the preview shows changes with the look and the camera too: followed while watched (EC-195)
    const look = (plugin.models as { canvas?: { look(view: string): ReadonlyState<unknown> } }).canvas?.look('main');
    const camera = (plugin.models as { camera?: { view(id: string): ReadonlyState<unknown> } }).camera?.view('main');
    // and a task that held the app ending (the preview paused for it renders again)
    this.#shows = [look, camera, exp.plan, plugin.models.tasks.list].filter((s): s is ReadonlyState<unknown> => !!s);
    // the image's block (no view, the lane busy) asked again when a view attaches or goes, and with the context
    this.#subs.push(changes(plugin.views, () => void this.check()));
    // Auto-crop claims a box only from a settled preview (EC-195): the render's own content box with its margin
    // (`config.export.crop.autoMargin`), as the preview shows it and the render crops
    this.autoBox = derive([this.autoCrop, exp.preview, this.previewImage], (auto, state, img) =>
      auto && state === 'settled' && img ? this.#contentCrop(img, plugin.config.export.crop.autoMargin) : undefined,
    );
    this.cropped = derive([this.autoCrop, this.crop], (auto, crop) => !auto && !!crop);
    // Expand is shown only with a crop (Auto-crop on, or a box): the form's hidden `hasCrop`
    this.#subs.push(
      derive([this.autoCrop, this.crop], (auto, crop) => auto || !!crop).subscribe((has) => {
        if (this.form.values.value.hasCrop !== has) this.form.set('hasCrop', has);
      }),
    );
    this.encoded = derive(
      {
        mode: this.mode,
        region: exp.region,
        auto: this.autoCrop,
        crop: this.crop,
        autoBox: this.autoBox,
        expand: this.expand,
        plan: this.plan,
      },
      (v) => {
        const shown = v.auto ? v.autoBox : v.crop;
        let r: CropBox | undefined;
        if (v.mode !== 'image' && v.region) r = v.region;
        else if (shown && v.expand > 0 && isPlan(v.plan)) {
          // the Expand in fractions of the frame, kept inside it
          const ex = v.expand / v.plan.width;
          const ey = v.expand / v.plan.height;
          const x = Math.max(0, shown.x - ex);
          const y = Math.max(0, shown.y - ey);
          r = {
            x,
            y,
            width: Math.min(1, shown.x + shown.width + ex) - x,
            height: Math.min(1, shown.y + shown.height + ey) - y,
          };
        }
        const same = (a: CropBox, b: CropBox) =>
          Math.abs(a.x - b.x) < Eps &&
          Math.abs(a.y - b.y) < Eps &&
          Math.abs(a.width - b.width) < Eps &&
          Math.abs(a.height - b.height) < Eps;
        return r && !(shown && same(r, shown)) ? r : undefined;
      },
    );
    this.reason = derive([this.plan, this.#blocked], (p, blocked) => ('refused' in p ? p.refused : blocked));
    this.output = derive([this.plan, this.format, this.autoCrop, this.request], (p, f, auto, request) => {
      if (!isPlan(p)) return p.refused;
      // a drawn crop's pixels with its Expand, as the render reads them
      const { width: w, height: h } = drawnRegion(request.crop, p.width, p.height) ?? p;
      const fmt = Formats.find(([v]) => v === f)?.[1] ?? f;
      return `${auto ? 'up to ' : ''}${w} × ${h} px · ${fmt}${p.tiles > 1 ? ` · ${p.tiles} tiles` : ''}`;
    });
  }

  /** A change of what the preview shows: an edit's (`edit`), the look's, the camera's, the plan's. */
  #edited(edit?: () => void, now = false) {
    this.#version++;
    edit?.();
    if (this.#exp.preview.value === 'settled') this.#exp.setPreview('stale');
    // mid-render: once more after it (the render in flight saw the older one)
    if (this.#running) this.#pending = true;
    if (!this.#watching) return;
    if (now) {
      if (this.#timer) clearTimeout(this.#timer);
      this.#timer = undefined;
      void this.renderPreview();
    } else this.#schedule();
  }

  #watching = false;
  /** What the preview shows besides the request: the look, the camera, the plan (followed only while watched). */
  readonly #shows: readonly ReadonlyState<unknown>[];
  #following: { unsubscribe(): void }[] = [];

  /**
   * The preview kept current while the section is shown: the look, the camera and the plan followed, again `debounceMs`
   * after what it shows changed. Starting renders once (what changed while paused); the returned stop pauses it: no
   * subscription, no render, no run while Export › Image is hidden (viewer › Export › Image).
   */
  watch(): () => void {
    if (this.#watching) return () => {};
    this.#watching = true;
    this.#following = this.#shows.map((s) => changes(s, () => this.#edited()));
    // the first picture at once, not after the debounce: the section opening resizes the stage, and each step of it
    // (the plan, the camera) restarted the wait, so the first preview came only once the layout was still; what changes
    // meanwhile renders once after it (the pending flag)
    this.#edited(undefined, true);
    return () => this.#pause();
  }

  /**
   * The outputs offered besides the image (the `export-output` parts' ids): a picked one no longer offered goes back to
   * the image, so no request goes out as an output that is not there.
   */
  offerOutputs(ids: readonly string[]) {
    if (this.mode.value !== 'image' && !ids.includes(this.mode.value)) this.mode.set('image');
  }

  #pause() {
    this.#watching = false;
    for (const s of this.#following.splice(0)) s.unsubscribe();
    if (this.#timer) clearTimeout(this.#timer);
    this.#timer = undefined;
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
    // paused while a task holds the app (a video rendering frame by frame on the shared pass): stale, again after it
    if (this.#held()) return void this.#exp.setPreview('stale');
    const version = this.#version;
    const k = this.#options.previewPx / Math.max(plan.width, plan.height);
    const width = Math.max(32, Math.round(plan.width * k));
    const height = Math.max(32, Math.round(plan.height * k));
    const { transparent, overlays } = this.request.value;
    this.#exp.setPreview('rendering');
    const r = await this.plugin.commands.run(
      'export.image',
      // the overlays drawn as the download draws them (Axes, Scale, Legend): a toggle shows in the preview, never a
      // render of the same picture again
      {
        size: { width, height },
        format: 'rgba',
        ...(transparent ? { transparent } : {}),
        ...(overlays ? { overlays } : {}),
      },
      // not a person's task (viewer › Export › Image): no status message, no task, nothing held
      { origin: 'person', quiet: true },
    );
    if (r.ok) this.previewImage.set({ data: r.value as Uint8Array, width, height, transparent: !!transparent });
    this.#exp.setPreview(r.ok && version === this.#version ? 'settled' : 'stale');
  }

  #held() {
    return this.plugin.models.tasks.list.value.some((t) => t.holds);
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

  /** The content box of a preview as a crop (fractions), grown by `padding` of its size a side inside the frame. */
  #contentCrop(img: PreviewImage, padding: number): CropBox {
    // the background the picture is drawn on: the canvas's, the shown one over the look's (a light theme's white), as
    // v5 crops against the canvas's renderer's (plugin › Canvas › Image: the image pass draws with the canvas's)
    const canvas = (
      this.plugin.models as {
        canvas?: {
          look(v: string): ReadonlyState<CanvasLook>;
          shownBackground(v: string): ReadonlyState<number | undefined>;
        };
      }
    ).canvas;
    const background = canvas?.shownBackground('main').value ?? canvas?.look('main').value.background.color ?? 0;
    const box = contentBox(img.data, img.width, img.height, background, img.transparent);
    const r = withMargin(box, img.width, img.height, padding);
    return { x: r.x / img.width, y: r.y / img.height, width: r.width / img.width, height: r.height / img.height };
  }

  dispose() {
    this.#pause();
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
    // the model's own (whether there is a crop), written from the crop's states
    if (changed === 'hasCrop') return;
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
    this.headroom.set(v.headroom);
    this.transparent.set(v.transparent);
    this.axes.set(v.axes);
    this.scale.set(v.scale);
    this.legend.set(v.legend);
    this.name.set(v.name);
    this.expand.set(v.expand);
    this.illumination.set({ extraIterations: v.extraIterations });
    this.guardBand.set(v.guardBand);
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

  /**
   * A manual crop (a drawn box, Crop's, Delete's none): Auto-crop off and the box, one step (one write of the request).
   * A box that is the whole frame is none (v5's `isFullFrame`).
   */
  setCrop(box: CropBox | undefined) {
    this.#manual(box && clampCrop(box, this.#minCrop()));
  }

  #manual(box: CropBox | undefined) {
    const whole = box && box.x <= Eps && box.y <= Eps && box.width >= 1 - Eps && box.height >= 1 - Eps;
    batch(() => {
      this.autoCrop.set(false);
      this.crop.set(whole ? undefined : box);
    });
  }

  /**
   * v5's `toggleAutocrop`: on, every render crops to its content (the box follows); off, the whole frame (v5 resets the
   * crop as it turns off). One step; a box kept from before goes either way.
   */
  setAutoCrop(on: boolean) {
    batch(() => {
      this.autoCrop.set(on);
      this.crop.set(undefined);
    });
  }

  /** v5's Reset crop: the whole frame (Auto-crop off, no box). One step. */
  resetCrop() {
    this.#manual(undefined);
  }

  /**
   * v5's Crop (offered with Auto-crop off): once, the settled preview's content box with a tenth of its size around it
   * (v5's padding), then a box like a drawn one (moved, resized). Waits for the preview to settle (`maxWaitMs`); none
   * without a picture.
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
    // the box shown (Auto-crop's too: moved, it is a manual one, as a drag's)
    const c = this.shownCrop();
    const f = this.#frame();
    if (c) this.#manual(clampCrop({ ...c, x: c.x + dxPx / f.width, y: c.y + dyPx / f.height }, this.#minCrop()));
  }

  /** The crop's right and bottom edges moved by frame pixels, its top-left corner kept (Alt+arrows). */
  resizeCrop(dwPx: number, dhPx: number) {
    const c = this.shownCrop();
    if (!c) return;
    const f = this.#frame();
    this.#manual(dragCrop(c, 'se', dwPx / f.width, dhPx / f.height, this.#minCrop()));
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
    this.#manual(dragCrop(from, handle, dx, dy, this.#minCrop()));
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
    return `${base}.${isJpeg(this.format.value) ? 'jpg' : this.format.value}`;
  }

  /** Renders through `export.image` (the one image path). */
  async render(request: ImageRequest = this.request.value): Promise<Uint8Array> {
    const r = await this.plugin.commands.run('export.image', request, { origin: 'person' });
    if (!r.ok) throw new RunRefused(r.message);
    const data = r.value as Blob | Uint8Array;
    return data instanceof Uint8Array ? data : new Uint8Array(await data.arrayBuffer());
  }

  /** Downloads the image; with Auto-crop, after the preview settles (up to `maxWaitMs`; then the render crops itself). */
  async download(): Promise<string> {
    if (this.autoCrop.value) await this.settled();
    const bytes = await this.render();
    const name = this.fileName();
    await this.ports.save({ name, bytes, type: `image/${isJpeg(this.format.value) ? 'jpeg' : this.format.value}` });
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

/** A person's run that did not do it: the status line says why (ui's commands §4.10), so no view says it again. */
export class RunRefused extends Error {}

/** Runs an action and says what it did, or why it failed, but not a refused run's. */
export function saying(say: (text: string) => void, action: () => Promise<string>): Promise<void> {
  return action().then(
    (text) => {
      if (text) say(text);
    },
    (e: unknown) => {
      if (!(e instanceof RunRefused)) say(String(e));
    },
  );
}

// the Camera, Session, Models and Geometry sections' models, from their own module
export {
  type CameraFacts,
  cameraFacts,
  ExportFilesModel,
  GeometryParams,
  ModelsParams,
  pngDataUrl,
  SessionParams,
} from './export-files-model.js';
