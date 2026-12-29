/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The `export` feature (plugin › Canvas › Image, Export): `export.image`, the one image path (a screenshot, a preview,
// a video frame, `StructView.image()`, a headless render), with its dry run returning the `ExportPlan`; and
// `plugin.models.export`, the Export view's state. The rendering and the encoders load with the first image.

import { type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand, StructModels } from '../../commands/types.js';
import { optional } from '../../models/scene-edit.js';
import { codedError } from '../../reporting/errors.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import {
  DefaultHdrHeadroom,
  DefaultImageQuality,
  type ExportPlan,
  type ImageRequest,
  type ImageResult,
  isRefusal,
  noEncoder,
  type PlanEnv,
  frameSize,
  resolvePlan,
} from './plan.js';
import type { PictureSize } from '@molstar/ui/picture/size';
import type { FrameRenderer, FrameRequest } from './render.js';
import type { ImageLegend } from './legend-overlay.js';
import type { Legend } from '../look/themes.js';

export type { AutoCrop, DrawnCrop, ExportPlan, ImageRequest, ImageResult, ImageSizePreset } from './plan.js';
export type { FrameRenderer, FrameRequest } from './render.js';

declare module '../../commands/table.js' {
  interface StructCommandTable {
    /** A run is stopped by its own `signal`. */
    'export.image': Cmd<Omit<ImageRequest, 'signal'>, ImageResult>;
  }
  interface StructDryRunTable {
    'export.image': ExportPlan;
  }
}

declare module '../../commands/types.js' {
  interface StructModels {
    /** The Export view's state (plugin › Canvas › Export): never saved. */
    readonly export: ExportModel;
  }
}

export type ExportOutput = 'image' | 'animation';
export type ExportPreview = 'idle' | 'rendering' | 'settled' | 'stale';
export interface ExportQueue {
  readonly running?: { readonly label: string; readonly done: number; readonly of: number; readonly unit: 'tiles' };
  readonly waiting: readonly string[];
}

/** `plugin.models.export`: the request being edited, its resolution (the dry run), the preview's state, the queue. */
export class ExportModel {
  readonly #request = new State<ImageRequest & { output: ExportOutput }>({ size: 'viewport', output: 'image' });
  readonly #plan = new State<ExportPlan | ExportRefusal | undefined>(undefined);
  readonly #preview = new State<ExportPreview>('idle');
  readonly #queue = new State<ExportQueue>({ waiting: [] });
  readonly #region = new State<ExportRegion | undefined>(undefined);
  readonly request: ReadonlyState<ImageRequest & { output: ExportOutput }> = this.#request.asReadonly;
  readonly plan: ReadonlyState<ExportPlan | ExportRefusal | undefined> = this.#plan.asReadonly;
  readonly preview: ReadonlyState<ExportPreview> = this.#preview.asReadonly;
  readonly queue: ReadonlyState<ExportQueue> = this.#queue.asReadonly;
  /**
   * The region another output encodes (an animation's: a drawn crop made even, an Auto-crop fitted to it), fractions
   * of the frame; none where it is the whole frame or not known (plugin › Canvas › Image, The frame renderer). Written
   * by the picked output's view only (its last plan's, then its run's); cleared when the output picked changes, the
   * view goes, or its plan is refused or its run fails or is cancelled. The preview outlines it.
   */
  readonly region: ReadonlyState<ExportRegion | undefined> = this.#region.asReadonly;
  #edited = false;

  constructor(
    private readonly env: () => PlanEnv,
    private readonly renderer: (request: FrameRequest) => Promise<FrameRenderer>,
  ) {}

  /**
   * A frame renderer (plugin › Canvas › Image, The frame renderer): the request resolved and the pass prepared once,
   * each frame raw RGBA on demand; for a run that holds the export lane (a video). Rejects with the refusal's code, or
   * `struct.view.none`.
   */
  frames(request: FrameRequest): Promise<FrameRenderer> {
    return this.renderer(request);
  }

  /**
   * A request resolved, not rendered: the dry run's path that needs no view (`export.image`'s `when` blocks a run, and
   * with it a dry run, without one).
   */
  resolve(request: ImageRequest): ExportPlan | ExportRefusal {
    const plan = resolvePlan(request, this.env());
    return isRefusal(plan)
      ? { refused: plan.message, code: plan.code, ...(plan.data ? { data: plan.data } : {}) }
      : plan;
  }

  /** The frame a request asks for, pixels, refused or not (a crop of it is in these); none for no size at all. */
  frameSize(request: ImageRequest): PictureSize | undefined {
    return frameSize(request, this.env());
  }

  /** The Export view's edit: the request changed and resolved again (the dry run); a settled preview goes stale. */
  edit(patch: Partial<ImageRequest> & { output?: ExportOutput }) {
    this.#edited = true;
    this.#request.set({ ...this.#request.value, ...patch });
    this.refresh();
    if (this.#preview.value === 'settled') this.#preview.set('stale');
  }

  /**
   * @internal Resolved again: the look or the view's size changed (what the request resolves to, what the preview
   * shows): a settled preview goes stale (EC-195).
   */
  refresh() {
    if (!this.#edited) return;
    this.#plan.set(this.resolve(this.#request.value));
    if (this.#preview.value === 'settled') this.#preview.set('stale');
  }

  /** @internal The preview's state, written by the viewer's preview (the same path at its side). */
  setPreview(state: ExportPreview) {
    this.#preview.set(state);
  }

  /** The region another output encodes (`region`), written by its view; none when it goes. */
  setRegion(region: ExportRegion | undefined) {
    this.#region.set(region);
  }

  /** @internal The queue, written by the runs. */
  setQueue(q: ExportQueue) {
    this.#queue.set(q);
  }
}

/** A region of the frame, fractions of it. */
export interface ExportRegion {
  readonly x: number;
  readonly y: number;
  readonly width: number;
  readonly height: number;
}

export interface ExportRefusal {
  readonly refused: string;
  readonly code: string;
  readonly data?: object;
}

const DefaultView = 'main';
const Models = new WeakMap<object, ExportModel>();

/** The legends of the themes in use (the look menu's: the canvas corner's), for an image's Legend. */
function legendsOf(ctx: StructFeatureContext): readonly ImageLegend[] {
  const menu = (ctx.models as { lookMenu?: { legends: { value: readonly { label: string; legend: Legend }[] } } })
    .lookMenu;
  return (menu?.legends.value ?? []).map((l) => ({ label: l.label, legend: l.legend }));
}

/** What resolving reads: the view's size and the device's render target when a view is attached. */
function planEnv(ctx: StructFeatureContext): PlanEnv {
  const view = ctx.views.value[0];
  const c = ctx.engine.canvas3d;
  const limits = c?.graphics.resources.limits;
  const cam = (ctx.models as { camera?: StructModels['camera'] }).camera?.view(DefaultView).value;
  return {
    config: ctx.config,
    look: ctx.models.canvas.drawnLook(DefaultView).value,
    ...(cam
      ? {
          camera: {
            distance: Math.hypot(...cam.position.map((x, i) => x - cam.target[i])),
            radius: cam.radius,
            near: cam.near,
            fov: (cam.fov * Math.PI) / 180,
            mode: cam.projection,
          },
        }
      : {}),
    ...(view ? { viewSize: view.size.value } : {}),
    ...(limits ? { maxTarget: Math.min(limits.maxRenderbufferSize, limits.maxTextureSize) } : {}),
    ...(c ? { pixelRatio: c.graphics.pixelRatio, shownScale: c.shownScale } : {}),
    effects: (c?.effects ?? ctx.engine.canvas3dEffects).all,
    traces: (view?.canvas.context?.passes?.set ?? ctx.engine.canvas3dPasses).has('illumination'),
  };
}

/** The `export.image` runs in flight, the lane's (an output takes the lane: one at a time, in order). */
const exportRuns = (ctx: StructFeatureContext) =>
  ctx.commands.runs.value.filter((r) => r.command.id === 'export.image');

export function exportCommands(ctx: StructFeatureContext): StructCommand[] {
  const model = Models.get(ctx.config)!;
  const busy = { message: 'An image is being exported', code: 'struct.export.busy' };
  // the person's or host's exports inside their run now (not a quiet one: a view's preview, a thumbnail, never what
  // makes another busy); a run waiting its turn is asked again then, and is not inside yet
  let active = 0;

  const image: StructCommand<ImageRequest, ImageResult> = {
    id: 'export.image',
    title: 'Export image',
    category: 'Export',
    effect: 'output',
    view: true,
    // a person waits on a download, a copy, a tiled image: it holds the app (the viewer's overlay; the preview is quiet)
    holds: true,
    params: () => ({
      view: optional(PD.Text(DefaultView)),
      size: PD.Value<ImageRequest['size']>('viewport'),
      crop: optional(PD.Value<NonNullable<ImageRequest['crop']>>('none')),
      transparent: optional(PD.Boolean(false)),
      overlays: optional(PD.Value<NonNullable<ImageRequest['overlays']>>({})),
      format: optional(PD.Select('png', PD.arrayToOptions(['png', 'jpeg', 'webp', 'rgba', 'jpeg-hdr'] as const))),
      quality: optional(PD.Numeric(DefaultImageQuality, { min: 0, max: 1 })),
      headroom: optional(PD.Numeric(DefaultHdrHeadroom, { min: 1.5, max: 16, step: 0.5 })),
      illumination: optional(PD.Value<NonNullable<ImageRequest['illumination']>>({})),
      guardBand: optional(PD.Select('off', PD.arrayToOptions(['off', 'auto'] as const))),
    }),
    // headless a dry run is `models.export.resolve` (the manager asks `when` of a dry run too); a second export waits
    // in the lane (`config.export.queue: 'wait'`) or is blocked while one is in flight (`refuse`)
    when: () =>
      !ctx.engine.canvas3d
        ? { message: 'No view is attached', code: 'struct.view.none' }
        : ctx.config.export.queue === 'refuse' && active > 0
          ? busy
          : true,
    check: (args) => {
      const plan = resolvePlan(args as unknown as ImageRequest, planEnv(ctx));
      return isRefusal(plan) ? plan : undefined;
    },
    async dryRun(args) {
      await ctx.models.canvas.ready({ image: true });
      const plan = resolvePlan(args, planEnv(ctx));
      if (isRefusal(plan)) throw codedError(plan.code as `struct.${string}`, plan.message);
      const missing = noEncoder(args.format);
      if (missing)
        throw codedError('struct.export.format-unsupported', missing, undefined, undefined, { field: 'format' });
      return plan;
    },
    async run(args, _ctx, signal, options) {
      if ((args.view ?? DefaultView) !== DefaultView)
        throw codedError('struct.view.not-found', `No view '${args.view}'`);
      if (!options.quiet) active++;
      try {
        // an image waits for what its settings name (plugin › Canvas › Parts), then is planned with it
        await ctx.models.canvas.ready({ image: true });
        const canvas3d = ctx.engine.canvas3d;
        if (!canvas3d) throw codedError('struct.view.none', 'No view is attached');
        // resolved when it starts: the look and the view may have changed while it waited in the lane
        const plan = resolvePlan(args, planEnv(ctx));
        if (isRefusal(plan)) throw codedError(plan.code as `struct.${string}`, plan.message);
        const label = `Image ${plan.width} × ${plan.height}`;
        const { renderImage } = await import('./render.js');
        // cancelled while it waited for its settings or its code: nothing is drawn, nothing saved
        signal.throwIfAborted();
        const r = await renderImage(
          args,
          plan,
          {
            ...planEnv(ctx),
            canvas3d,
            legends: legendsOf(ctx),
            onTile: (done, of) => {
              // a quiet run (the view's preview) holds nothing: not the queue's running export (the busy overlay's)
              if (!options.quiet) model.setQueue({ ...model.queue.value, running: { label, done, of, unit: 'tiles' } });
              options.onProgress?.({ current: done, max: of, label: `Rendering ${done + 1} of ${of} tiles` });
            },
            noHdr: (reason) =>
              ctx.report({
                code: 'struct.export.no-hdr',
                severity: 'info',
                message: `Saved as a standard JPEG: ${reason}`,
              }),
            warn: (off) =>
              ctx.report({
                code: 'struct.export.effects-off',
                severity: 'warning',
                message: `Turned off for a tiled image: ${off.join(', ')}`,
              }),
          },
          signal,
        );
        return {
          data: r.image,
          changed: false,
          message: `${r.width} × ${r.height}${r.tiles > 1 ? `, ${r.tiles} tiles` : ''}`,
        };
      } finally {
        // a quiet run never set `running`: a person's export running beside it keeps its own (the busy overlay)
        if (!options.quiet) {
          active--;
          model.setQueue({ waiting: model.queue.value.waiting });
        }
      }
    },
  };
  return [image];
}

export const ExportFeature: StructFeature = {
  id: 'export',
  title: 'Export',
  depends: ['canvas'],
  models(ctx) {
    const model = new ExportModel(
      () => planEnv(ctx),
      async (request) => {
        await ctx.canvasMade();
        await ctx.models.canvas.ready({ image: !request.draft });
        const canvas3d = ctx.engine.canvas3d;
        if (!canvas3d) throw codedError('struct.view.none', 'No view is attached');
        const env = planEnv(ctx);
        const plan = resolvePlan(request, env);
        if (isRefusal(plan)) throw codedError(plan.code as `struct.${string}`, plan.message);
        const warn = (off: readonly string[]) =>
          ctx.report({
            code: 'struct.export.effects-off',
            severity: 'warning',
            message: `Turned off: ${off.join(', ')}`,
          });
        return (await import('./render.js')).frameRenderer(request, plan, {
          ...env,
          canvas3d,
          warn,
          legends: legendsOf(ctx),
        });
      },
    );
    Models.set(ctx.config, model);
    return { export: model };
  },
  commands: exportCommands,
  init(ctx) {
    const model = Models.get(ctx.config)!;
    // the plan follows what it reads: the look (tiles' effects and overlap) and the view (its size, the device)
    let sizes: { unsubscribe(): void }[] = [];
    const subs = [
      // the waiting exports: the lane's queued runs of `export.image`
      ctx.commands.runs.subscribe(() => {
        const waiting = exportRuns(ctx)
          .filter((r) => r.status === 'queued')
          .map((r) => `Export image ${r.id}`);
        const now = model.queue.value;
        if (waiting.join() !== now.waiting.join()) model.setQueue({ ...now, waiting });
      }),
      ctx.models.canvas.drawnLook(DefaultView).subscribe(() => model.refresh()),
      // an effect or pass joined (a lazy canvas part loaded): what the tiles overlap by
      ctx.models.canvas.drawn.subscribe(() => model.refresh()),
      ctx.views.subscribe((views) => {
        for (const s of sizes) s.unsubscribe();
        sizes = views.map((v) => v.size.subscribe(() => model.refresh()));
        model.refresh();
      }),
    ];
    return () => {
      for (const s of [...subs, ...sizes]) s.unsubscribe();
      Models.delete(ctx.config);
    };
  },
};

export { ExportFeature as Export };
