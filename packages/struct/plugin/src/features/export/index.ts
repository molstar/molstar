/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `export` feature (plugin › Canvas › Image, Export): `export.image`, the one image path (a screenshot, a preview,
// a video frame, `StructView.image()`, a headless render), with its dry run returning the `ExportPlan`; and
// `plugin.models.export`, the export card's view state. The rendering and the encoders load with the first image.

import { type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand } from '../../commands/types.js';
import { optional } from '../../models/scene-edit.js';
import { codedError } from '../../reporting/errors.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import { type ExportPlan, type ImageRequest, type ImageResult, isRefusal, type PlanEnv, resolvePlan } from './plan.js';

export type { ExportPlan, ImageRequest, ImageResult, ImageSizePreset } from './plan.js';

declare module '../../commands/table.js' {
  interface StructCommandTable {
    'export.image': Cmd<ImageRequest, ImageResult>;
  }
  interface StructDryRunTable {
    'export.image': ExportPlan;
  }
}

declare module '../../commands/types.js' {
  interface StructModels {
    /** The export card's view state (plugin › Canvas › Export): never saved. */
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
  readonly #plan = new State<ExportPlan | { refused: string; code: string } | undefined>(undefined);
  readonly #preview = new State<ExportPreview>('idle');
  readonly #queue = new State<ExportQueue>({ waiting: [] });
  readonly request: ReadonlyState<ImageRequest & { output: ExportOutput }> = this.#request.asReadonly;
  readonly plan: ReadonlyState<ExportPlan | { refused: string; code: string } | undefined> = this.#plan.asReadonly;
  readonly preview: ReadonlyState<ExportPreview> = this.#preview.asReadonly;
  readonly queue: ReadonlyState<ExportQueue> = this.#queue.asReadonly;

  constructor(private readonly env: () => PlanEnv) {}

  /** The card's edit: the request changed and resolved again (the dry run); a settled preview goes stale. */
  edit(patch: Partial<ImageRequest> & { output?: ExportOutput }) {
    const next = { ...this.#request.value, ...patch };
    this.#request.set(next);
    const plan = resolvePlan(next, this.env());
    this.#plan.set(isRefusal(plan) ? { refused: plan.message, code: plan.code } : plan);
    if (this.#preview.value === 'settled') this.#preview.set('stale');
  }

  /** @internal The preview's state, written by the viewer's preview (the same path at its side). */
  setPreview(state: ExportPreview) {
    this.#preview.set(state);
  }

  /** @internal The queue, written by the runs. */
  setQueue(q: ExportQueue) {
    this.#queue.set(q);
  }
}

const DefaultView = 'main';
const Models = new WeakMap<object, ExportModel>();

/** What resolving reads: the view's size and the device's render target when a view is attached. */
function planEnv(ctx: StructFeatureContext): PlanEnv {
  const view = ctx.views.value[0];
  const c = ctx.engine.canvas3d;
  const limits = c?.graphics.resources.limits;
  return {
    config: ctx.config,
    look: ctx.models.canvas.look(DefaultView).value,
    ...(view ? { viewSize: view.size.value } : {}),
    ...(limits ? { maxTarget: Math.min(limits.maxRenderbufferSize, limits.maxTextureSize) } : {}),
  };
}

export function exportCommands(ctx: StructFeatureContext): StructCommand[] {
  const model = Models.get(ctx.config)!;
  // one export at a time: a second waits for the first (`config.export.queue`: `wait`) or is refused
  let last: Promise<unknown> = Promise.resolve();
  let running = 0;

  const image: StructCommand<ImageRequest, ImageResult> = {
    id: 'export.image',
    title: 'Export image',
    category: 'Export',
    effect: 'output',
    view: true,
    params: () => ({
      view: optional(PD.Text(DefaultView)),
      size: PD.Value<ImageRequest['size']>('viewport'),
      crop: optional(PD.Value<NonNullable<ImageRequest['crop']>>('none')),
      transparent: optional(PD.Boolean(false)),
      overlays: optional(PD.Value<NonNullable<ImageRequest['overlays']>>({})),
      format: optional(PD.Select('png', PD.arrayToOptions(['png', 'jpeg', 'webp', 'rgba'] as const))),
      quality: optional(PD.Numeric(0.92, { min: 0, max: 1 })),
    }),
    when: () =>
      running && ctx.config.export.queue === 'refuse'
        ? { message: 'An image is being exported', code: 'struct.export.busy' }
        : true,
    check: (args) => {
      const plan = resolvePlan(args as unknown as ImageRequest, planEnv(ctx));
      return isRefusal(plan) ? plan : undefined;
    },
    async dryRun(args) {
      const plan = resolvePlan(args, planEnv(ctx));
      if (isRefusal(plan)) throw codedError(plan.code as `struct.${string}`, plan.message);
      return plan;
    },
    async run(args, _ctx, signal, options) {
      if ((args.view ?? DefaultView) !== DefaultView)
        throw codedError('struct.view.not-found', `No view '${args.view}'`);
      const canvas3d = ctx.engine.canvas3d;
      if (!canvas3d) throw codedError('struct.view.none', 'No view is attached');
      const plan = resolvePlan(args, planEnv(ctx)) as ExportPlan;
      running += 1;
      const mine = last.then(async () => {
        const { renderImage } = await import('./render.js');
        const label = `Image ${plan.width} × ${plan.height}`;
        try {
          return await renderImage(
            args,
            plan,
            {
              ...planEnv(ctx),
              canvas3d,
              onTile: (done, of) => {
                model.setQueue({ ...model.queue.value, running: { label, done, of, unit: 'tiles' } });
                options.onProgress?.({ current: done, max: of, label: `Rendering ${done + 1} of ${of} tiles` });
              },
              warn: (off) =>
                ctx.report({
                  code: 'struct.export.effects-off',
                  severity: 'warning',
                  message: `Turned off for a tiled image: ${off.join(', ')}`,
                }),
            },
            signal,
          );
        } finally {
          running -= 1;
          model.setQueue({ waiting: [] });
        }
      });
      last = mine.catch(() => undefined);
      const r = await mine;
      return {
        data: r.image,
        changed: false,
        message: `${r.width} × ${r.height}${r.tiles > 1 ? `, ${r.tiles} tiles` : ''}`,
      };
    },
  };
  return [image];
}

export const ExportFeature: StructFeature = {
  id: 'export',
  title: 'Export',
  depends: ['canvas'],
  models(ctx) {
    const model = new ExportModel(() => planEnv(ctx));
    Models.set(ctx.config, model);
    return { export: model };
  },
  commands: exportCommands,
  init(ctx) {
    return () => {
      Models.delete(ctx.config);
    };
  },
};

export { ExportFeature as Export };
