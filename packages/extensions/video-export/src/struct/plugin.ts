/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Video export's Struct* plugin part, loaded (the package's `_spec`, Plugin part): `video.export`, an output that holds
// the app, rendering an animation frame by frame on the held clock through the frame renderer below `export.image`
// and encoding it with the composed backend; `video.encoders`, a read cached by its args; the model the Animation side
// reads. Imported only by the stub's `load`.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import {
  codedError,
  type StructCommand,
  type StructExtension,
  type StructExtensionContext,
} from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';
import type { VideoRendererBackend } from '../backend.js';
import { alignmentOf, type BackendOption, backendLoader, backendValues, listEncoders } from './encoders.js';
import { runVideo, videoPlan } from './run.js';
import { animationOptions, defaultAnimation, type Engine, otherAnimations, type TaskHost } from './tasks.js';
import {
  type AnimationOption,
  type EncodersArgs,
  type EncodersResult,
  VideoCommandIds as Ids,
  type VideoExportArgs,
  VideoExportId,
  type VideoModel,
  type VideoPlan,
  type VideoResult,
} from './types.js';

/** The composition's options (`videoExport({ backend })`): the encoder, the WebCodecs one by default. */
export interface VideoExportOptions {
  readonly backend?: BackendOption;
}

/** Each plugin's engine (its engine hook's), by its models. */
const Engines = new WeakMap<object, Engine>();

class Model implements VideoModel {
  readonly #last = new State<VideoResult | undefined>(undefined);
  readonly last: ReadonlyState<VideoResult | undefined> = this.#last.asReadonly;
  readonly animations: ReadonlyState<readonly AnimationOption[]>;
  readonly defaultAnimation: ReadonlyState<string>;

  constructor(
    private readonly ctx: StructExtensionContext,
    private readonly host: TaskHost,
  ) {
    // read again with what decides them: the scene (structures, frames), the story, the views
    const m = ctx.models as unknown as Record<string, { value?: unknown } | undefined>;
    const inputs = [
      ctx.models.scene.roots,
      m.snapshots && (m.snapshots as unknown as { steps: ReadonlyState<unknown> }).steps,
    ]
      .concat((m.snapshots as { transitionDuration?: ReadonlyState<unknown> } | undefined)?.transitionDuration ?? [])
      .filter((s): s is ReadonlyState<unknown> => !!s);
    this.animations = derive(inputs, () => animationOptions(host), sameOptions);
    this.defaultAnimation = derive(this.animations, () => defaultAnimation(host));
  }

  clear() {
    this.#last.set(undefined);
  }

  paramsOf(id: string): PD.Params | undefined {
    const name = id.replace(/^animation:/, '');
    if (name === id) return undefined;
    const a = otherAnimations(this.host.engine).find((x) => x.name === name);
    return a?.params(this.host.engine) as PD.Params | undefined;
  }

  setLast(r: VideoResult | undefined) {
    this.#last.set(r);
  }

  withDefaults(args: VideoExportArgs): VideoExportArgs {
    const d = this.ctx.config.video?.defaults ?? {};
    return {
      ...d,
      ...args,
      ...(d.encoding || args.encoding ? { encoding: { ...d.encoding, ...args.encoding } } : {}),
      ...(d.frame || args.frame ? { frame: { ...d.frame, ...args.frame } } : {}),
    };
  }
}

/** An optional param: absent unless given, so `config.video.defaults` fill it (`withDefaults`). */
const optional = <P extends PD.Any>(p: P): P => PD.Optional(p as PD.Base<unknown>) as unknown as P;

const sameOptions = (a: readonly AnimationOption[], b: readonly AnimationOption[]) =>
  JSON.stringify(a) === JSON.stringify(b);

function commands(
  ctx: StructExtensionContext,
  model: Model,
  host: TaskHost,
  backend: () => Promise<VideoRendererBackend>,
) {
  const encoders = new Map<string, Promise<EncodersResult>>();
  const exportVideo: StructCommand<VideoExportArgs, VideoResult> = {
    id: Ids.export,
    title: 'Export a video',
    category: 'Export',
    effect: 'output',
    // a person waits on it: the busy overlay with its frames and Cancel (cancellable by its signal only)
    holds: true,
    // a story's or a trajectory's frames change the document; the run puts it back (EC-397)
    restores: true,
    params: () => ({
      animation: optional(PD.Text('')),
      params: optional(PD.Value<object>({})),
      length: optional(PD.Numeric(4, { min: 0.1 })),
      fps: optional(PD.Numeric(30, { min: 1, max: 120, step: 1 })),
      format: optional(PD.Select('mp4', PD.arrayToOptions(['mp4', 'webm', 'mov', 'mkv'] as const))),
      quality: optional(
        PD.Select('high', PD.arrayToOptions(['low', 'medium', 'high', 'very-high', 'bitrate'] as const)),
      ),
      encoding: optional(PD.Value<object>({})),
      name: optional(PD.Text('')),
      frame: optional(PD.Value<object>({})),
    }),
    when: () => (host.engine.canvas3d ? true : { message: 'No view is attached', code: 'struct.view.none' }),
    async dryRun(args): Promise<VideoPlan> {
      const b = await backend();
      return videoPlan(host, b, model.withDefaults(args));
    },
    async run(args, _ctx, signal, options) {
      const b = await backend();
      // the file kept until the next Render (EC-400)
      model.setLast(undefined);
      const r = await runVideo(host, b, model.withDefaults(args), signal, (current, max, label) =>
        options.onProgress?.({ current, max, label }),
      );
      model.setLast(r);
      return {
        data: r,
        changed: false,
        message: `Saved ${r.file.name} · ${(r.bytes / 1e6).toFixed(1)} MB`,
      };
    },
  };
  const listing: StructCommand<EncodersArgs, EncodersResult> = {
    id: Ids.encoders,
    title: 'Video encoders',
    category: 'Export',
    effect: 'read',
    safe: true,
    params: () => ({
      width: PD.Numeric(1920, { min: 1 }),
      height: PD.Numeric(1080, { min: 1 }),
      fps: PD.Numeric(30, { min: 1, max: 120 }),
    }),
    async run(args) {
      // cached by its args for the session: a check asked again per edit costs nothing
      const key = `${args.width}x${args.height}@${args.fps}`;
      let r = encoders.get(key);
      if (!r) {
        r = backend().then((b) => listEncoders(b, args));
        encoders.set(key, r);
        r.catch(() => encoders.delete(key));
      }
      const value = await r;
      return { data: value, changed: false, message: `${value.options.filter((o) => o.ok).length} encoders` };
    },
  };
  return [exportVideo, listing];
}

/** The loaded part with the composition's options. */
export function videoExtension(options: VideoExportOptions = {}): StructExtension {
  const backend = backendLoader(options.backend);
  const parts = new WeakMap<object, { model: Model; host: TaskHost }>();
  const partOf = (ctx: StructExtensionContext) => {
    let part = parts.get(ctx.models);
    if (!part) {
      const engine = Engines.get(ctx.models);
      if (!engine) throw codedError('struct.extension.failed', 'Video export has no engine');
      const host: TaskHost = { ctx, engine };
      part = { model: new Model(ctx, host), host };
      parts.set(ctx.models, part);
    }
    return part;
  };
  return {
    id: VideoExportId,
    title: 'Video export',
    async engineHook({ engine, registrar, models }) {
      Engines.set(models, engine);
      // v5's Other (Unwind assembly, Spin structure, Animate time) until animation providers exist (F-ANIM-3)
      const { ExportableEngineAnimations } = await import('@molstar/struct-plugin/engine/animations');
      const known = new Set(engine.managers.animation.animations.map((a) => a.name));
      const animations = ExportableEngineAnimations.filter((a) => !known.has(a.name));
      if (animations.length) registrar.registryEntry({ animations });
      registrar.add(() => {
        Engines.delete(models);
        parts.delete(models);
      });
    },
    models: (ctx) => ({ video: partOf(ctx).model }),
    commands: (ctx) => {
      const { model, host } = partOf(ctx);
      return commands(ctx, model, host, backend);
    },
  };
}

export { alignmentOf, backendValues };
