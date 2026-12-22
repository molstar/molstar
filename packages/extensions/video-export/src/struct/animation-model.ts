/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Export › Animation's model (the package's `_spec`, Viewer part), DOM-free: under the shared frame (the export model's
// request: size, crop, overlays), the animation select (the four, then Other; one that cannot play greyed with its
// reason), the animation's own params in one form, frame rate, format, quality, Encoding folded, name; the footer's
// states (checking, greyed with its reason, the output line, Render, Saved with Save again and its x, Cancelled) from
// `video.export`'s dry run and run. Saving is a port.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import type { StructFile, StructPlugin, StructResult } from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';
import {
  type AnimationOption,
  type EncodersResult,
  type VideoExportArgs,
  VideoCodecs,
  VideoCommandIds,
  VideoDefaults,
  VideoExportId,
  VideoFormats,
  type VideoModel,
  type VideoPlan,
  VideoQualities,
  type VideoResult,
} from './types.js';

/** What the view lends: saving a file (the page's download). */
export interface AnimationPorts {
  save(file: StructFile): Promise<void> | void;
}

/** The animations that cannot play now, each with why: the select lists them greyed with it (`disableChoices`). */
export function animationReasons(options: readonly AnimationOption[]): ReadonlyMap<string, string> {
  const reasons = new Map<string, string>();
  for (const o of options) if (o.reason) reasons.set(o.id, o.reason);
  return reasons;
}

/** v5's presets (Encoding › Preset): a frame rate and a quality. */
export const VideoPresets = {
  balanced: { label: 'Balanced (default)', fps: 30, quality: 'high' },
  preview: { label: 'Fast preview', fps: 15, quality: 'medium' },
  'high-quality': { label: 'High quality', fps: 30, quality: 'very-high' },
  smooth: { label: 'Smooth motion', fps: 60, quality: 'high' },
} as const;

const Rates = [24, 25, 30, 50, 60] as const;
const hide = (f: (v: Record<string, any>) => boolean) => ({ hideIf: (v: any) => f(v) });
const isTask = (t: string) => (v: Record<string, any>) => v.animation !== t;

/** The form's params: the animation, its own rows (by `hideIf`), frame rate, format, quality, Encoding, name. */
export function animationParams(options: readonly AnimationOption[]) {
  const animations = options.map((o) => [o.id, o.label] as [string, string]);
  const axes: [string, string][] = [
    ['up', 'Up'],
    ['right', 'Right'],
    ['forward', 'Forward'],
    ['custom', 'Custom'],
  ];
  const custom = (label: string) =>
    PD.Numeric(
      0,
      { min: -1, max: 1, step: 0.01 },
      {
        label,
        ...hide((v) => v.axis !== 'custom' || (v.animation !== 'spin' && v.animation !== 'rock')),
      },
    );
  return {
    animation: PD.Select<string>('spin', animations, { label: 'Animation' }),
    turns: PD.Numeric(
      VideoDefaults.spin.turns,
      { min: 1, max: 10, step: 1 },
      { label: 'Turns', ...hide(isTask('spin')) },
    ),
    angle: PD.Numeric(
      VideoDefaults.rock.angle,
      { min: 0, max: 180, step: 1 },
      { label: 'Angle (±°)', ...hide(isTask('rock')) },
    ),
    swings: PD.Numeric(
      VideoDefaults.rock.swings,
      { min: 1, max: 10, step: 1 },
      { label: 'Swings', ...hide(isTask('rock')) },
    ),
    axis: PD.Select<string>('up', axes, {
      label: 'Axis',
      ...hide((v) => v.animation !== 'spin' && v.animation !== 'rock'),
    }),
    // v5's free axis (camera space), under Custom: up is (0, -1, 0)
    axisX: custom('Axis x'),
    axisY: { ...custom('Axis y'), defaultValue: -1 },
    axisZ: custom('Axis z'),
    direction: PD.Select<string>(
      'ccw',
      [
        ['ccw', 'Counter-clockwise'],
        ['cw', 'Clockwise'],
      ],
      { label: 'Direction', ...hide(isTask('spin')) },
    ),
    steps: PD.Select<string>(
      'all',
      [
        ['all', 'The whole story'],
        ['current', "This step's animation"],
      ],
      { label: 'Steps', ...hide(isTask('story')) },
    ),
    pacing: PD.Select<string>(
      'frame',
      [
        ['frame', 'A frame per video frame'],
        ['length', 'Fill a length'],
      ],
      { label: 'Pacing', ...hide(isTask('trajectory')) },
    ),
    mode: PD.Select<string>(
      'once',
      [
        ['once', 'Once'],
        ['loop', 'Loop'],
        ['palindrome', 'Palindrome'],
      ],
      { label: 'Mode', ...hide(isTask('trajectory')) },
    ),
    trajectoryDirection: PD.Select<string>(
      'forward',
      [
        ['forward', 'Forward'],
        ['backward', 'Backward'],
      ],
      { label: 'Direction', ...hide(isTask('trajectory')) },
    ),
    // Spin and Rock always; Trajectory filling a length; Story and Other only when they have none (EC-393)
    length: PD.Numeric(
      VideoDefaults.spin.seconds,
      { min: 0.1, max: 600, step: 0.1 },
      {
        label: 'Length (s)',
        ...hide(
          (v) =>
            !(
              v.animation === 'spin' ||
              v.animation === 'rock' ||
              (v.animation === 'trajectory' && v.pacing === 'length') ||
              (v.animation === 'trajectory' && v.mode === 'loop') ||
              v.needsLength
            ),
        ),
      },
    ),
    needsLength: PD.Boolean(false, { isHidden: true }),
    rate: PD.Select<string>(
      '30',
      [...Rates.map((r) => [String(r), `${r} fps`] as [string, string]), ['custom', 'Custom']],
      { label: 'Frame rate' },
    ),
    fps: PD.Numeric(
      30,
      { min: 1, max: 120, step: 1 },
      { label: 'Frames a second', ...hide((v) => v.rate !== 'custom') },
    ),
    format: PD.Select<string>('mp4', VideoFormats as [string, string][], { label: 'Format' }),
    quality: PD.Select<string>('high', VideoQualities as [string, string][], {
      label: 'Quality',
      ...hide((v) => v.quantized),
    }),
    quantization: PD.Numeric(
      18,
      { min: 10, max: 51, step: 1 },
      {
        label: 'Quantization',
        description: 'Lower values keep more detail (the H.264 WASM encoder)',
        ...hide((v) => !v.quantized),
      },
    ),
    quantized: PD.Boolean(false, { isHidden: true }),
    encoding: PD.Group(
      {
        preset: PD.Select<string>(
          'balanced',
          Object.entries(VideoPresets).map(([k, p]) => [k, p.label] as [string, string]),
          { label: 'Preset' },
        ),
        codec: PD.Select<string>('auto', [['auto', "The format's"], ...(VideoCodecs as [string, string][])], {
          label: 'Codec',
        }),
        bitrate: PD.Numeric(VideoDefaults.bitrate, { min: 0.1, max: 200, step: 0.1 }, { label: 'Bitrate (Mbps)' }),
        bitrateMode: PD.Select<string>(
          'variable',
          [
            ['variable', 'Variable'],
            ['constant', 'Constant'],
          ],
          { label: 'Bitrate mode' },
        ),
        keyFrameInterval: PD.Numeric(
          VideoDefaults.keyFrameInterval,
          { min: 0.1, max: 60, step: 0.1 },
          {
            label: 'Keyframe interval (s)',
          },
        ),
        hardwareAcceleration: PD.Select<string>(
          'no-preference',
          [
            ['no-preference', 'Automatic'],
            ['prefer-hardware', 'Prefer hardware'],
            ['prefer-software', 'Prefer software'],
          ],
          { label: 'Hardware acceleration' },
        ),
        profile: PD.Text('', { label: 'Codec profile', placeholder: 'Automatic' }),
        alpha: PD.Select<string>(
          'discard',
          [
            ['discard', 'Opaque'],
            ['keep', 'Transparent'],
          ],
          { label: 'Transparency', description: 'VP9 in WebM or MKV only' },
        ),
      },
      { label: 'Encoding', isExpanded: false },
    ),
    name: PD.Text('', { label: 'Name' }),
  };
}

export type AnimationParams = ReturnType<typeof animationParams>;
export type AnimationValues = PD.Values<AnimationParams>;

/** The footer's state: what it says and whether Render runs. */
export type FooterState =
  | { readonly kind: 'checking' }
  | { readonly kind: 'refused'; readonly reason: string }
  | { readonly kind: 'ready'; readonly plan: VideoPlan }
  | { readonly kind: 'rendering' }
  | { readonly kind: 'saved'; readonly result: VideoResult }
  | { readonly kind: 'cancelled' }
  | { readonly kind: 'failed'; readonly reason: string };

/** A run by id, untyped (an extension's commands are not in the plugin's typed table). */
type RunById = (id: string, args: object, options?: object) => Promise<StructResult>;

const mb = (bytes: number) => `${(bytes / 1e6).toFixed(1)} MB`;
const codecLabel = (c: string) => VideoCodecs.find(([k]) => k === c)?.[1] ?? c;

/** What an encoder's even sides cut: each side cut named ("101 → 100 px"), both as "101 × 77 → 100 × 76 px". */
function cutLine(
  size: { width: number; height: number },
  rounded: { width: number; height: number } | undefined,
  codec: string | undefined,
): string | undefined {
  if (!rounded) return undefined;
  const wide = rounded.width !== size.width;
  const tall = rounded.height !== size.height;
  const to = codec ? ` px for ${codecLabel(codec)}` : ' px';
  if (wide && tall) return `${rounded.width} × ${rounded.height} → ${size.width} × ${size.height}${to}`;
  if (wide) return `${rounded.width} → ${size.width}${to}`;
  if (tall) return `${rounded.height} → ${size.height}${to}`;
  return undefined;
}

/** The footer's output line for a plan (EC-394, EC-396, EC-401; the encoder where it is the MP4 fallback). */
export function outputLine(plan: VideoPlan): string {
  // a sampled Auto-crop's size is known when the run starts: the whole frame's at most
  const size = `${plan.upTo ? 'up to ' : ''}${plan.width} × ${plan.height}`;
  const parts = [size, `${plan.frames} frames`, `${plan.seconds.toFixed(1)} s`];
  const cut = cutLine(plan, plan.rounded, plan.codec);
  if (cut) parts.push(cut);
  // the MP4 fallback encodes it: the browser's H.264 cannot at this size (or there is none)
  if (plan.software) parts.push(`${codecLabel(plan.codec)} in software`);
  if (plan.unused?.length) parts.push(`${plan.unused.join(', ')} not used`);
  if (plan.silent) parts.push('Narration is not recorded');
  return parts.join(' · ');
}

/** The info line for a saved file: its name and size, and the pixels an encoder's even sides cut (EC-394). */
export function savedLine(r: VideoResult): string {
  const parts = [`Saved ${r.file.name}`, mb(r.bytes)];
  const cut = cutLine(r, r.rounded, r.codec);
  if (cut) parts.push(cut);
  return parts.join(' · ');
}

/** Export › Animation's state; `dispose` when its view goes. */
export class AnimationModel {
  readonly form: ParamsFormModel<AnimationParams>;
  /** Other's form: the engine animation's own params, while one is picked. */
  readonly otherForm = new State<ParamsFormModel | undefined>(undefined);
  readonly footer = new State<FooterState>({ kind: 'checking' });
  /** The encoders here (`video.encoders`), once checked. */
  readonly encoders = new State<EncodersResult | undefined>(undefined);
  /** What the footer's action does now: Render greyed with its reason, the info line. */
  readonly reason: ReadonlyState<string | undefined>;
  readonly info: ReadonlyState<string>;
  readonly #video: VideoModel;
  readonly #subs: { unsubscribe(): void }[] = [];
  #checks = 0;
  #disposed = false;

  constructor(
    private readonly plugin: StructPlugin,
    private readonly ports: AnimationPorts,
  ) {
    const video = (plugin.models.ext[VideoExportId] as { video?: VideoModel } | undefined)?.video;
    if (!video) throw new Error('Video export is not loaded');
    this.#video = video;
    const params = animationParams(video.animations.value);
    const d = video.withDefaults({});
    this.form = new ParamsFormModel(
      params,
      { ...PD.getDefaultValues(params), ...this.#fromArgs(d) },
      {
        onChange: (_v, changed) => this.#changed(changed),
      },
    );
    this.form.disableChoices('animation', animationReasons(video.animations.value));
    this.reason = derive(this.footer, (f) =>
      f.kind === 'checking'
        ? 'Checking the encoder…'
        : f.kind === 'refused' || f.kind === 'failed'
          ? f.reason
          : f.kind === 'rendering'
            ? 'Rendering…'
            : undefined,
    );
    this.info = derive(this.footer, (f) =>
      f.kind === 'ready'
        ? outputLine(f.plan)
        : f.kind === 'saved'
          ? savedLine(f.result)
          : f.kind === 'cancelled'
            ? 'Cancelled · nothing saved'
            : f.kind === 'refused' || f.kind === 'failed'
              ? f.reason
              : f.kind === 'checking'
                ? 'Checking the encoder…'
                : '',
    );
    // the animation's options follow what is loaded; the shared frame and the args ask the dry run again
    this.#subs.push(
      video.animations.subscribe((o) => {
        const p = animationParams(o).animation;
        // the select's options in place (a story added while the tab is open), the form drawn again
        (this.form.params as { animation: PD.Select<string> }).animation.options = p.options;
        this.form.disableChoices('animation', animationReasons(o));
        this.form.load({ ...this.form.values.value });
      }),
      // the region the video encodes, outlined on the shared preview (plugin › Canvas › Image, The frame renderer:
      // `models.export.region`): the current request's, never an earlier one's: gone at once when the request changes
      // (a crop dragged, a size), then the dry run's; a run's (its fitted Auto-crop's) when it ends; none when refused,
      // failed or cancelled; a kept file's (`video.last`) never
      plugin.models.export.request.subscribe(() => {
        plugin.models.export.setRegion(undefined);
        void this.check();
      }),
    );
    this.#pickAnimation(this.form.values.value.animation);
    // a file rendered before (this view or one closed meanwhile) shown with Save again and its x (EC-400)
    const last = video.last.value;
    if (last) this.footer.set({ kind: 'saved', result: last });
    void this.checkEncoders().then(() => this.check());
  }

  /** `video.export`'s args (`config.video.defaults`) as the form's values: every row they name (fix-round 6). */
  #fromArgs(a: VideoExportArgs): Partial<AnimationValues> {
    const p = (a.params ?? {}) as Record<string, any>;
    const e = a.encoding ?? {};
    const animation = a.animation ?? this.#video.defaultAnimation.value;
    const fps = a.fps ?? VideoDefaults.fps;
    const out: Record<string, unknown> = {
      animation,
      rate: (Rates as readonly number[]).includes(fps) ? String(fps) : 'custom',
      fps,
    };
    const set = (k: string, v: unknown) => v !== undefined && (out[k] = v);
    set('turns', p.turns);
    set('angle', p.angle);
    set('swings', p.swings);
    if (typeof p.axis === 'string') set('axis', p.axis);
    else if (p.axis && typeof p.axis === 'object') {
      Object.assign(out, { axis: 'custom', axisX: p.axis.x, axisY: p.axis.y, axisZ: p.axis.z });
    }
    if (animation === 'trajectory') set('trajectoryDirection', p.direction);
    else set('direction', p.direction);
    set('steps', p.steps);
    set('pacing', p.pacing);
    set('mode', p.mode);
    set('length', a.length);
    set('format', a.format);
    set('quality', a.quality);
    set('quantization', e.quantization);
    set('name', a.name);
    const defaults = PD.getDefaultValues(this.form?.params ?? animationParams([])).encoding;
    out.encoding = {
      ...defaults,
      ...(e.codec ? { codec: e.codec } : {}),
      ...Object.fromEntries(
        (['bitrate', 'bitrateMode', 'keyFrameInterval', 'hardwareAcceleration', 'profile', 'alpha'] as const)
          .filter((k) => e[k] !== undefined)
          .map((k) => [k, e[k]]),
      ),
    };
    return out as Partial<AnimationValues>;
  }

  /** The form's values as `video.export`'s args (the shared frame is the export model's: not here). */
  args(): VideoExportArgs {
    const v = this.form.values.value;
    const e = v.encoding;
    const id = v.animation;
    const axis = v.axis === 'custom' ? { x: v.axisX, y: v.axisY, z: v.axisZ } : v.axis;
    const params: object =
      id === 'spin'
        ? { turns: v.turns, axis, direction: v.direction }
        : id === 'rock'
          ? { angle: v.angle, swings: v.swings, axis }
          : id === 'story'
            ? { steps: v.steps }
            : id === 'trajectory'
              ? { pacing: v.pacing, mode: v.mode, direction: v.trajectoryDirection }
              : (this.otherForm.value?.values.value ?? {});
    const fps = v.rate === 'custom' ? v.fps : Number(v.rate);
    const needs =
      id === 'spin' ||
      id === 'rock' ||
      v.needsLength ||
      (id === 'trajectory' && (v.pacing === 'length' || v.mode === 'loop'));
    return {
      animation: id as VideoExportArgs['animation'],
      params,
      ...(needs ? { length: v.length } : {}),
      fps,
      format: v.format as VideoExportArgs['format'],
      quality: v.quality as VideoExportArgs['quality'],
      encoding: {
        ...(e.codec !== 'auto' ? { codec: e.codec as never } : {}),
        bitrate: e.bitrate,
        bitrateMode: e.bitrateMode as 'variable' | 'constant',
        keyFrameInterval: e.keyFrameInterval,
        hardwareAcceleration: e.hardwareAcceleration as never,
        profile: e.profile,
        alpha: e.alpha as 'discard' | 'keep',
        ...(v.quantized ? { quantization: v.quantization } : {}),
      },
      ...(v.name.trim() ? { name: v.name.trim() } : {}),
    };
  }

  #run(id: string, args: object, options?: object): Promise<StructResult> {
    return (this.plugin.commands as unknown as { run: RunById }).run(id, args, options);
  }

  #rendering() {
    return this.footer.value.kind === 'rendering';
  }

  #changed(changed: string) {
    const v = this.form.values.value;
    if (changed === 'animation') this.#pickAnimation(v.animation);
    if (changed === 'encoding' && v.encoding.preset !== this.#preset) {
      // a preset sets the frame rate and the quality (v5's presets)
      this.#preset = v.encoding.preset;
      const p = VideoPresets[v.encoding.preset as keyof typeof VideoPresets];
      if (p) this.form.load({ ...this.form.values.value, rate: String(p.fps), fps: p.fps, quality: p.quality });
    }
    void this.check();
  }

  #preset = 'balanced';

  /** An animation picked: Other's own form; whether it asks for a length (none of its own, EC-393). */
  #pickAnimation(id: string) {
    const params = this.#video.paramsOf(id);
    this.otherForm.set(
      params
        ? new ParamsFormModel(params, PD.getDefaultValues(params), { onChange: () => void this.check() })
        : undefined,
    );
    const option = this.#video.animations.value.find((o) => o.id === id);
    const needs = !option?.task && option?.seconds === undefined;
    const story = id === 'story' && option?.seconds === undefined;
    if (this.form.values.value.needsLength !== (needs || story))
      this.form.load({ ...this.form.values.value, needsLength: needs || story });
  }

  /** `video.encoders` at the shared frame's size: which formats encode here, the WASM encoder's Quantization. */
  async checkEncoders(): Promise<EncodersResult | undefined> {
    const plan = this.plugin.models.export.resolve(this.plugin.models.export.request.value);
    const size = 'refused' in plan ? { width: 1920, height: 1080 } : plan;
    const fps = this.args().fps ?? 30;
    const r = await this.#run(VideoCommandIds.encoders, { width: size.width, height: size.height, fps });
    if (!r.ok || this.#disposed) return undefined;
    const value = r.value as EncodersResult;
    this.encoders.set(value);
    if (!!value.quantization !== this.form.values.value.quantized)
      this.form.load({ ...this.form.values.value, quantized: !!value.quantization });
    return value;
  }

  /** Asks the dry run whether Render can run now (latest wins): the footer's line or its reason. */
  async check(): Promise<void> {
    if (this.#disposed || this.#rendering()) return;
    const n = ++this.#checks;
    const keep = this.footer.value.kind === 'saved' ? this.footer.value : undefined;
    if (!keep) this.footer.set({ kind: 'checking' });
    const r = await this.#run(VideoCommandIds.export, this.args(), { dryRun: true });
    if (n !== this.#checks || this.#disposed || this.#rendering()) return;
    this.plugin.models.export.setRegion(r.ok ? (r.value as VideoPlan).region : undefined);
    if (keep && this.footer.value === keep) return;
    this.footer.set(r.ok ? { kind: 'ready', plan: r.value as VideoPlan } : { kind: 'refused', reason: r.message });
  }

  /** Render: `video.export` (the task holds the app: the busy overlay with its frames and Cancel), then saves. */
  async render(): Promise<string> {
    this.footer.set({ kind: 'rendering' });
    const r = await this.#run(VideoCommandIds.export, this.args(), { origin: 'person' });
    if (!r.ok) {
      const cancelled = r.code === 'aborted';
      if (!this.#disposed) {
        this.plugin.models.export.setRegion(undefined);
        this.footer.set(cancelled ? { kind: 'cancelled' } : { kind: 'failed', reason: r.message });
      }
      // the footer shows it here, the status line says a person's run (ui's commands §4.10)
      return '';
    }
    // the run's result is the plugin's (`video.last`): saved even when the view went meanwhile, shown by the next one
    const result = r.value as VideoResult;
    if (!this.#disposed) {
      this.plugin.models.export.setRegion(result.region);
      this.footer.set({ kind: 'saved', result });
    }
    await this.ports.save(result.file);
    return `Saved ${result.file.name} · ${mb(result.bytes)}`;
  }

  /** Save again: the kept file (EC-400). */
  async saveAgain(): Promise<string> {
    const f = this.footer.value;
    if (f.kind !== 'saved') return '';
    await this.ports.save(f.result.file);
    return `Saved ${f.result.file.name}`;
  }

  /** Clear the file (the info line's x): the kept file dropped, back to the output line. */
  clear() {
    this.#video.clear();
    this.footer.set({ kind: 'checking' });
    void this.check();
  }

  dispose() {
    this.#disposed = true;
    for (const s of this.#subs.splice(0)) s.unsubscribe();
    this.plugin.models.export.setRegion(undefined);
  }
}
