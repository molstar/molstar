/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Export mock's stand-in image path: the image settings (the `export.image` command's params), the rules a request
// is checked by (size range, `config.export.image.maxPixels`, the device limit, tiling), a fake preview scheduler
// (rest, minimum interval, settled or stale) and a fake export queue. Fake data; deleted with the mock.

import { State } from '@molstar/core/reactive';
import { StatusModel } from '@molstar/ui/status/status-model';
import { type CommandResult, FakeStructPlugin } from '../../support/fake-plugin.js';

// --- The drafted numbers (views.md and canvas.md rows) ---

export const Limits = {
  /** `viewerSpec.export.image.sidePx`: a side, in px. */
  minSide: 128,
  maxSide: 8192,
  /** `config.export.image.maxPixels` (8,192²; 256 MB as RGBA). */
  maxPixels: 67_108_864,
  /** `config.export.tile.overlapPx`, the floor. */
  overlapPx: 64,
  /** `viewerSpec.export.preview.restMs` and `.minIntervalMs`. */
  restMs: 250,
  minIntervalMs: 500,
  /** `config.export.image.dpi`. */
  dpi: 300,
};

/** The fake device's render-target limit: past it a frame is rendered in tiles. */
export const DeviceMaxSide = 4096;
/** The fake canvas's size: what the "Viewport" size is. */
export const ViewportSize = { width: 1180, height: 664 };

export type SizeId = 'viewport' | 'hd' | 'full-hd' | 'uhd' | '8k' | 'custom' | 'print';
export const presets: Record<string, { width: number; height: number; label: string }> = {
  viewport: { ...ViewportSize, label: 'Viewport' },
  hd: { width: 1280, height: 720, label: 'HD' },
  'full-hd': { width: 1920, height: 1080, label: 'Full HD' },
  uhd: { width: 3840, height: 2160, label: '4K' },
  '8k': { width: 7680, height: 4320, label: '8K' },
};

/** A crop box: fractions of the frame. */
export interface Crop {
  x: number;
  y: number;
  width: number;
  height: number;
}

export interface ImageParams {
  size: SizeId;
  custom: { width: number; height: number };
  print: { width: number; height: number; unit: 'mm' | 'in'; dpi: number };
  crop: 'none' | 'auto' | 'box';
  box: Crop;
  format: 'png' | 'jpeg' | 'webp';
  quality: number;
  transparent: boolean;
  axes: boolean;
  scale: boolean;
  legend: boolean;
  name: string;
}

/** The animation output's own options (the video export extension's params): what the form edits, flattened. */
export interface AnimationParams {
  animation: { name: string; params: Record<string, unknown> };
  duration: number;
  fps: string;
  format: 'mp4' | 'webm' | 'gif';
  quality: 'high' | 'medium' | 'low';
}

export const defaultAnimation = (): AnimationParams => ({
  animation: { name: 'spin', params: { speed: 1, axis: 'y' } },
  duration: 6,
  fps: '30',
  format: 'mp4',
  quality: 'high',
});

export type OutputKind = 'image' | 'animation';

export const defaultParams = (): ImageParams => ({
  size: 'viewport',
  custom: { width: 2000, height: 1500 },
  print: { width: 85, height: 60, unit: 'mm', dpi: Limits.dpi },
  crop: 'auto',
  box: { x: 0.2, y: 0.15, width: 0.6, height: 0.7 },
  format: 'png',
  quality: 90,
  transparent: false,
  axes: false,
  scale: false,
  legend: false,
  name: '',
});

// --- Geometry ---

export const printToPx = (p: ImageParams['print']) => {
  const inches = p.unit === 'mm' ? 1 / 25.4 : 1;
  return { width: Math.round(p.width * inches * p.dpi), height: Math.round(p.height * inches * p.dpi) };
};

/** The frame's size in px: a preset, the custom size, or the print size at its DPI. */
export function frameSize(p: ImageParams): { width: number; height: number } {
  if (p.size === 'custom') return p.custom;
  if (p.size === 'print') return printToPx(p.print);
  const s = presets[p.size];
  return { width: s.width, height: s.height };
}

/** The picture's content box in the frame (what auto-crop would claim): the fake structure, moved by the camera. */
export function contentBox(frame: { width: number; height: number }, camera: number): Crop {
  const unit = 0.62 * Math.min(frame.width / 100, frame.height / 80);
  const w = 100 * unit;
  const h = 80 * unit;
  const shift = [0, 0.05, -0.04][camera % 3];
  const x = (frame.width - w) / 2 + shift * frame.width;
  const y = (frame.height - h) / 2 - shift * frame.height * 0.5;
  return { x: x / frame.width, y: y / frame.height, width: w / frame.width, height: h / frame.height };
}

/** Auto-crop: the content box with a small margin, kept inside the frame. */
export function padded(box: Crop, margin = 0.03): Crop {
  const x = Math.max(0, box.x - margin);
  const y = Math.max(0, box.y - margin);
  return {
    x,
    y,
    width: Math.min(1 - x, box.width + 2 * margin),
    height: Math.min(1 - y, box.height + 2 * margin),
  };
}

export interface Plan {
  frame: { width: number; height: number };
  /** The crop in effect (fractions), if any. */
  crop?: Crop;
  output: { width: number; height: number };
  tiles?: { cols: number; rows: number; count: number };
  /** Bytes as RGBA, before encoding. */
  rgbaBytes: number;
  problem?: { message: string; hint: string };
}

/** Resolves a request as the image path would (canvas.md, The image path 1 and 2): the one rule set the card and the command share. */
export function plan(p: ImageParams, autoBox: Crop | undefined): Plan {
  const frame = frameSize(p);
  const crop = p.crop === 'box' ? p.box : p.crop === 'auto' ? autoBox : undefined;
  const output = crop
    ? { width: Math.round(frame.width * crop.width), height: Math.round(frame.height * crop.height) }
    : frame;
  const result: Plan = { frame, crop, output, rgbaBytes: frame.width * frame.height * 4 };
  const fmt = (n: number) => n.toLocaleString('en-US');
  const bad = (m: string, hint: string) => ({ message: m, hint });
  if (!(frame.width >= 1 && frame.height >= 1)) {
    return { ...result, problem: bad('The size must be positive.', 'Enter a width and a height.') };
  }
  if (Math.min(frame.width, frame.height) < Limits.minSide || Math.max(frame.width, frame.height) > Limits.maxSide) {
    return {
      ...result,
      problem: bad(
        `${fmt(frame.width)} × ${fmt(frame.height)} px is out of range: a side is ${Limits.minSide}–${fmt(Limits.maxSide)} px.`,
        p.size === 'print' ? 'Lower the DPI or the print size.' : 'Pick a size within the range.',
      ),
    };
  }
  if (frame.width * frame.height > Limits.maxPixels) {
    return {
      ...result,
      problem: bad(
        `${fmt(frame.width * frame.height)} px is past the memory bound of ${fmt(Limits.maxPixels)} px (8,192²).`,
        'Lower the size.',
      ),
    };
  }
  if (crop && (output.width < Limits.minSide / 4 || output.height < Limits.minSide / 4)) {
    return {
      ...result,
      problem: bad(`The crop is ${output.width} × ${output.height} px: too small.`, 'Drag the box larger.'),
    };
  }
  const side = Math.max(frame.width, frame.height);
  if (side > DeviceMaxSide) {
    const tile = DeviceMaxSide - 2 * Limits.overlapPx;
    const cols = Math.ceil(frame.width / tile);
    const rows = Math.ceil(frame.height / tile);
    result.tiles = { cols, rows, count: cols * rows };
  }
  return result;
}

export const sizeText = (s: { width: number; height: number }) =>
  `${s.width.toLocaleString('en-US')} × ${s.height.toLocaleString('en-US')} px`;

export const bytesText = (n: number) =>
  n >= 2 ** 30
    ? `${(n / 2 ** 30).toFixed(1)} GB`
    : n >= 2 ** 20
      ? `${Math.round(n / 2 ** 20)} MB`
      : `${Math.round(n / 1024)} KB`;

/** The file name as F-EXPORT-6 says: bad characters replaced, the extension added, else from the loaded entries. */
export function fileName(p: ImageParams, loaded = '1cbs'): string {
  const base = (p.name.trim() || loaded).replace(/[\\/:*?"<>|\u0000-\u001f]/g, '_').replace(/\.(png|jpe?g|webp)$/i, '');
  return `${base}.${p.format === 'jpeg' ? 'jpg' : p.format}`;
}

// --- The mock: plugin, params, preview, queue ---

export interface Job {
  name: string;
  tiles: number;
  tile: number;
  /** Waiting behind another export. */
  queued: boolean;
}

export interface ExportMockOptions {
  /** The output that shows first. */
  kind?: OutputKind;
  params?: Partial<ImageParams>;
  animation?: Partial<AnimationParams>;
  /** Start a render at once (a story that shows the progress). */
  rendering?: boolean;
  /** The scene never settles (an illumination converging, an animation playing). */
  holdSettling?: boolean;
}

export class ExportMock {
  readonly plugin = new FakeStructPlugin();
  readonly params = new State<ImageParams>({ ...defaultParams() });
  /** Whether the Image section shows: a folded section previews nothing (EC-195). */
  readonly imageOpen = new State(true);
  /** The card's top switch: Image | Animation share the frame (size, crop), each has its own options. */
  readonly kind: State<OutputKind>;
  readonly animation = new State<AnimationParams>(defaultAnimation());
  /** A running animation render: frames done of the total. */
  readonly animJob = new State<{ frame: number; total: number } | undefined>(undefined);
  readonly camera = new State(0);
  readonly settled = new State(false);
  /** The content box of the last settled preview: what auto-crop claims. */
  readonly settledBox = new State<Crop | undefined>(undefined);
  /** How many previews were rendered. */
  readonly previews = new State(0);
  readonly holdSettling: State<boolean>;
  readonly noClipboard = new State(false);
  /** A mock control: the browser refuses the file at the end of a Download (a command that ran and failed). */
  readonly saveFails = new State(false);
  readonly queuePolicy = new State<'wait' | 'refuse'>('wait');
  readonly job = new State<Job | undefined>(undefined);
  readonly waiting = new State<readonly Job[]>([]);
  /**
   * What the person must act on, in place: the picture to copy by hand when the clipboard is blocked. A finished action
   * is a toast instead, and a failed one an error there with its hint and Retry (`status`, visual-language.md B9).
   */
  readonly outcome = new State<{ manualCopy: true; size: string } | undefined>(undefined);
  /** The stage's status line: finished actions as toasts (`@molstar/ui`'s `StatusModel`; fades, logged, spoken). */
  readonly status = new StatusModel();

  #timer: ReturnType<typeof setTimeout> | undefined;
  #lastRender = 0;
  #previewKey = '';
  #tick: ReturnType<typeof setTimeout> | undefined;

  constructor(options: ExportMockOptions = {}) {
    this.params.set({ ...defaultParams(), ...options.params });
    this.kind = new State<OutputKind>(options.kind ?? 'image');
    this.animation.set({ ...defaultAnimation(), ...options.animation });
    this.holdSettling = new State(options.holdSettling ?? false);
    this.#register();
    this.markStale();
    if (options.rendering) queueMicrotask(() => this.render());
  }

  dispose() {
    clearTimeout(this.#timer);
    clearTimeout(this.#tick);
    clearTimeout(this.#animTick);
  }

  patch(p: Partial<ImageParams>) {
    const next = { ...this.params.value, ...p };
    // Switching to a box starts from what auto-crop claims, so the box is where the person saw it.
    if (p.crop === 'box' && this.params.value.crop !== 'box') {
      const frame = frameSize(next);
      const c = padded(contentBox(frame, this.camera.value));
      next.box = c;
    }
    this.params.set(next);
    this.#maybeStale();
  }

  moveCamera() {
    this.camera.set(this.camera.value + 1);
    this.markStale();
  }

  /** The auto-crop's box as the plugin knows it: the last settled preview's, never the current one while moving. */
  autoBox(): Crop | undefined {
    const b = this.settledBox.value;
    return b ? padded(b) : undefined;
  }

  plan(): Plan {
    return plan(this.params.value, this.autoBox());
  }

  // --- the preview: after a rest, at most every minIntervalMs, only while shown ---

  #maybeStale() {
    const p = this.params.value;
    const key = [
      p.size,
      p.size === 'custom' ? JSON.stringify(p.custom) : '',
      p.size === 'print' ? JSON.stringify(p.print) : '',
      p.transparent,
      p.axes,
      p.scale,
      p.legend,
    ].join('|');
    if (key !== this.#previewKey) this.markStale();
  }

  markStale() {
    const p = this.params.value;
    this.#previewKey = [
      p.size,
      p.size === 'custom' ? JSON.stringify(p.custom) : '',
      p.size === 'print' ? JSON.stringify(p.print) : '',
      p.transparent,
      p.axes,
      p.scale,
      p.legend,
    ].join('|');
    this.settled.set(false);
    this.#schedule();
  }

  /** The person opened or folded the Image section. */
  setImageOpen(open: boolean) {
    this.imageOpen.set(open);
    if (open) this.markStale();
    else clearTimeout(this.#timer);
  }

  /** The mock's "Keep settling" switch. */
  setHold(hold: boolean) {
    this.holdSettling.set(hold);
    if (!hold) this.markStale();
  }

  #schedule() {
    clearTimeout(this.#timer);
    if (!this.imageOpen.value) return;
    const wait = Math.max(Limits.restMs, this.#lastRender + Limits.minIntervalMs - Date.now());
    this.#timer = setTimeout(() => {
      this.#lastRender = Date.now();
      this.plugin.commands.run('export.image', {
        params: this.params.value,
        preview: true,
        size: previewSize(frameSize(this.params.value)),
      });
      this.previews.set(this.previews.value + 1);
      if (this.holdSettling.value) {
        // Still moving: the preview is drawn but never settled, so auto-crop claims nothing new.
        this.#timer = undefined;
        return;
      }
      this.settledBox.set(contentBox(frameSize(this.params.value), this.camera.value));
      this.settled.set(true);
    }, wait);
  }

  // --- the export queue (F-EXPORT-7: one at a time) ---

  #register() {
    this.plugin.register('export.image', (a: { params: ImageParams; preview?: boolean }): CommandResult => {
      const p = plan(a.params, this.autoBox());
      if (p.problem) {
        return {
          ok: false,
          class: 'invalid',
          message: p.problem.message,
          hint: p.problem.hint,
          detail: { code: 'struct.export.invalid' },
        };
      }
      if (a.preview) return { ok: true, changed: false };
      if ((this.job.value || this.waiting.value.length) && this.queuePolicy.value === 'refuse') {
        return {
          ok: false,
          class: 'blocked',
          message: 'An export is already running.',
          hint: 'Wait for it to finish.',
          detail: { code: 'struct.export.busy' },
        };
      }
      return { ok: true, changed: false, value: { name: fileName(a.params), tiles: p.tiles?.count ?? 1, plan: p } };
    });
    this.plugin.register('export.copy-image', (a: { params: ImageParams }): CommandResult => {
      if (this.noClipboard.value) {
        return {
          ok: false,
          class: 'unavailable',
          message: 'The clipboard is not available.',
          hint: 'Download the image instead.',
          detail: { code: 'struct.export.no-clipboard' },
        };
      }
      const p = plan(a.params, this.autoBox());
      if (p.problem) return { ok: false, class: 'invalid', message: p.problem.message, hint: p.problem.hint };
      return { ok: true, changed: false, value: p };
    });
    // A stand-in: the draft gives a request a `signal`, not a command (see the notes).
    // The camera's read and its file (views.md, Export 5): stand-ins; the plugin's `camera.snapshot` is a read.
    this.plugin.register('camera.snapshot', (): CommandResult => ({ ok: true, changed: false }));
    this.plugin.register('camera.save-view', (): CommandResult => ({ ok: true, changed: false }));
    this.plugin.register('export.cancel', (): CommandResult => {
      if (this.animJob.value) {
        this.#finishAnimation(false);
        return { ok: true, changed: true };
      }
      if (!this.job.value) return { ok: true, changed: false };
      this.#finish(false);
      return { ok: true, changed: true };
    });
    // The video export extension's output: the same frame (size, crop), its own options.
    this.plugin.register(
      'export.animation',
      (a: { params: ImageParams; animation: AnimationParams }): CommandResult => {
        const p = plan(a.params, this.autoBox());
        if (p.problem) {
          return { ok: false, class: 'invalid', message: p.problem.message, hint: p.problem.hint };
        }
        if (this.animJob.value) {
          return {
            ok: false,
            class: 'blocked',
            message: 'A render is already running.',
            hint: 'Wait for it to finish or cancel it.',
          };
        }
        return { ok: true, changed: false, value: { plan: p } };
      },
    );
  }

  download() {
    const params = this.params.value;
    const r = this.plugin.commands.run<{ name: string; tiles: number; plan: Plan }>('export.image', { params });
    if (!r.ok) {
      this.#failed(r, () => this.download());
      return;
    }
    const { name, tiles, plan: pl } = r.value!;
    const job: Job = { name, tiles, tile: 0, queued: false };
    // The crop was claimed from the last settled preview: say so when the scene has moved since.
    this.#pendingNote = !this.settled.value && params.crop === 'auto' ? ' · crop from the last settled preview' : '';
    this.#pendingSize = pl.output;
    this.#pendingBytes = params.format === 'png' ? 0.55 : 0.2;
    if (this.job.value) this.waiting.set([...this.waiting.value, { ...job, queued: true }]);
    else this.#start(job);
  }

  /**
   * A command that ran and failed (visual-language.md B9): posted to the status line with its hint and Retry, staying
   * until dismissed; never in the card. A size or crop out of range (`invalid`) is a check on what is typed: the card
   * shows it in place already (the plan's problem), and the footer's action is refused there, not posted.
   */
  #failed(r: { class?: string; message: string; hint?: string }, retry: () => void) {
    if (r.class === 'invalid') return;
    this.status.post(r.message, 'error', { detail: r.hint, actions: [{ label: 'Retry', run: retry }] });
  }

  #pendingNote = '';
  #pendingSize = { width: 0, height: 0 };
  #pendingBytes = 0.5;

  #start(job: Job) {
    this.outcome.set(undefined);
    this.job.set({ ...job, queued: false, tile: job.tiles > 1 ? 1 : 0 });
    const step = () => {
      const j = this.job.value;
      if (!j) return;
      if (j.tiles > 1 && j.tile < j.tiles) {
        this.job.set({ ...j, tile: j.tile + 1 });
        this.#tick = setTimeout(step, 350);
      } else this.#finish(true);
    };
    this.#tick = setTimeout(step, job.tiles > 1 ? 350 : 700);
  }

  #finish(ok: boolean) {
    clearTimeout(this.#tick);
    const j = this.job.value;
    this.job.set(undefined);
    if (j && ok && this.saveFails.value) {
      this.#failed(
        {
          message: `Could not save ${j.name}: the browser blocked the download.`,
          hint: 'Allow downloads for this page, or use Copy.',
        },
        () => this.download(),
      );
    } else if (j) {
      const px = this.#pendingSize.width * this.#pendingSize.height;
      this.status.post(
        ok
          ? `Saved ${j.name} · ${sizeText(this.#pendingSize)} · ${bytesText(px * 4 * this.#pendingBytes * 0.3)}${this.#pendingNote}`
          : `Cancelled ${j.name}: nothing was saved`,
        ok ? 'success' : 'info',
      );
    }
    const [next, ...rest] = this.waiting.value;
    this.waiting.set(rest);
    if (next) this.#start(next);
  }

  /** Render the animation: frames at the frame rate over the duration, a timer standing in for the encoder. */
  render() {
    const a = this.animation.value;
    const r = this.plugin.commands.run<{ plan: Plan }>('export.animation', { params: this.params.value, animation: a });
    if (!r.ok) {
      this.#failed(r, () => this.render());
      return;
    }
    this.outcome.set(undefined);
    this.#animSize = r.value!.plan.output;
    const total = Math.max(1, Math.round(a.duration * Number(a.fps)));
    this.animJob.set({ frame: 0, total });
    const step = () => {
      const j = this.animJob.value;
      if (!j) return;
      if (j.frame < j.total) {
        this.animJob.set({ ...j, frame: Math.min(j.total, j.frame + Math.max(1, Math.round(j.total / 40))) });
        this.#animTick = setTimeout(step, 90);
      } else this.#finishAnimation(true);
    };
    this.#animTick = setTimeout(step, 90);
  }

  #animTick: ReturnType<typeof setTimeout> | undefined;
  #animSize = { width: 0, height: 0 };

  #finishAnimation(ok: boolean) {
    clearTimeout(this.#animTick);
    const a = this.animation.value;
    const name = `${this.params.value.name.trim() || '1cbs'}.${a.format}`;
    this.animJob.set(undefined);
    this.status.post(
      ok
        ? `Saved ${name} · ${sizeText(this.#animSize)} · ${a.duration} s at ${a.fps} fps`
        : `Cancelled ${name}: nothing was saved`,
      ok ? 'success' : 'info',
    );
  }

  copy() {
    const r = this.plugin.commands.run<Plan>('export.copy-image', { params: this.params.value });
    if (r.ok) {
      this.outcome.set(undefined);
      this.status.post(`Copied to the clipboard · ${sizeText(r.value!.output)}`, 'success');
    } else if (r.detail?.code === 'struct.export.no-clipboard') {
      // The clipboard is blocked: the picture goes into the card for the person to copy by hand (the one in-place case).
      this.outcome.set({ manualCopy: true, size: sizeText(this.plan().output) });
    } else this.#failed(r, () => this.copy());
  }
}

/** The preview's size: `viewerSpec.export.preview.sidePx` (512) on its long side. */
function previewSize(frame: { width: number; height: number }) {
  const k = 512 / Math.max(frame.width, frame.height);
  return { width: Math.max(1, Math.round(frame.width * k)), height: Math.max(1, Math.round(frame.height * k)) };
}
