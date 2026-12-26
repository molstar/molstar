/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Camera } from '@molstar/graphics/canvas3d/camera';
import { Viewport } from '@molstar/graphics/canvas3d/camera/util';
import { codedError, type StructExtensionContext, type StructRunOptions } from '@molstar/struct-plugin';
import type { HeldFiles, StructSceneModel } from '@molstar/struct-plugin/extension';
import type { CameraState, FramedEngine } from '@molstar/struct-plugin/features/camera/headless';
import { formatDiagnostic } from '../language/diagnostics.js';
import type { ScriptResult } from '../language/script.js';
import { scriptTexts } from './console-model.js';
import { StructScriptHost, type TextCamera } from './host.js';
import { type NamesModel, refOf } from './names.js';
import { type EngineTree, Ops, type RunInGroup } from './ops.js';
import type { ScriptRunValue } from './plugin.js';
import type { ScriptFile } from './stub.js';
import { type Lens, sameView, viewOf } from './views.js';
import { type AddedPort, scriptWords } from './words.js';

// What a run of a text needs of the plugin (_spec §11.1), for `script.run` and for a page's script (§12): the host in
// its group, its camera, what a failure says.

/** The engine's tree per plugin (its models are the key): set by the engine hook. */
export const Engines = new WeakMap<object, EngineTree>();

export const sceneOf = (ctx: StructExtensionContext) => (ctx.models as unknown as { scene: StructSceneModel }).scene;

/** The composed parts a text's camera is made with (plugin › Canvas › Camera). */
interface CameraParts {
  readonly camera?: { view(id?: string): { readonly value: CameraState } };
  readonly canvas?: {
    committedLook(): {
      readonly value: { readonly camera: { readonly projection: Lens['mode']; readonly fov: number } };
    };
  };
}

interface CameraConfig {
  readonly camera: {
    readonly headlessSize: readonly [number, number];
    readonly transition: { readonly durationMs: number };
  };
}

/** The plugin's camera, as a text moves it: by a view, at once, with no frame of the canvas. */
export interface LiveCamera extends Omit<TextCamera, 'aims' | 'framesLoads'> {
  /**
   * The canvas frames nothing by itself till `release` (what a commit adds or takes away would have it reset), so a run
   * that leaves the camera leaves it where a person has it.
   */
  hold(): { release(): void };
}

export function liveCamera(ctx: StructExtensionContext, signal: AbortSignal): LiveCamera | undefined {
  const { camera, canvas } = ctx.models as unknown as CameraParts;
  const engine = Engines.get(ctx.models) as unknown as FramedEngine | undefined;
  if (!camera || !engine) return undefined;
  const config = (ctx.config as CameraConfig).camera;
  const read = () => {
    const { canvas3d } = engine;
    if (!canvas3d) return viewOf(camera.view().value);
    // (what was asked of the canvas before is done, not left to its next frame)
    canvas3d.commit(true);
    return viewOf(canvas3d.camera.getSettledSnapshot());
  };
  return {
    read,
    lens() {
      const look = canvas?.committedLook().value.camera ?? camera.view().value;
      const canvasCamera = engine.canvas3d?.camera;
      const frame = canvasCamera && Camera.getFrame(Viewport(), canvasCamera);
      return {
        mode: look.projection,
        fov: (look.fov * Math.PI) / 180,
        size: frame?.width && frame.height ? [frame.width, frame.height] : config.headlessSize,
      };
    },
    async put(view, glides = false) {
      // one under way would go on, frame by frame, and with no frames never get there
      if (!glides) engine.canvas3d?.camera.transition.complete();
      if (sameView(read(), view)) return;
      const { position, target, up, radius } = view;
      const args = {
        camera: { position: [...position], target: [...target], up: [...up], radius },
        durationMs: glides ? config.transition.durationMs : 0,
      };
      if (!signal.aborted) await ctx.commands.run('camera.set', args, { signal, quiet: true });
      // cancelled, before or meanwhile
      if (signal.aborted) await ctx.commands.run('camera.set', args, HostsOwn);
      const { canvas3d } = engine;
      if (!canvas3d) return;
      canvas3d.commit(true);
      // (an empty scene's canvas takes no reset)
      if (!sameView(viewOf(canvas3d.camera.getSettledSnapshot()), view)) canvas3d.camera.setState({ ...view }, 0);
    },
    hold() {
      const { canvas3d } = engine;
      if (!canvas3d || canvas3d.props.camera.manualReset) return { release() {} };
      canvas3d.setProps({ camera: { manualReset: true } }, true);
      return {
        release() {
          canvas3d.commit(true);
          canvas3d.setProps({ camera: { manualReset: false } }, true);
          // how far the scene reaches, which a commit says only where it may reset
          const radiusMax = (canvas3d.boundingSphere?.radius ?? 0) * canvas3d.props.sceneRadiusFactor;
          if (radiusMax > 0) canvas3d.camera.setState({ radiusMax });
        },
      };
    },
  };
}

/** The name of the document as a run of a text begins with it. */
const Before = 'before';

/**
 * A run of a text to be taken back where it fails: by the run itself, since the runner does it only once the run is
 * over, and the canvas, which nothing holds then, would frame what came back.
 */
export function takenBack(ctx: StructExtensionContext): () => Promise<void> {
  ctx.checkpoint.mark(Before);
  return async () => {
    // (a plugin disposed has nothing to go back to; what cannot be made again the runner says)
    await ctx.checkpoint.backTo(Before).catch(() => false);
  };
}

/** What puts back a cancelled run's camera is the plugin's own: given the run's signal it would not run. */
const HostsOwn = { origin: 'host', quiet: true } as const;

/** A run's work, with what failed as it was read ahead failing for the same reason, not asked for again. */
export function withoutAskingAgain<T>(ctx: StructExtensionContext, held: unknown, work: () => Promise<T>): Promise<T> {
  const { failed } = (held ?? {}) as Partial<HeldFiles>;
  const engine = Engines.get(ctx.models) as { managers?: { asset?: object } } | undefined;
  const assets = engine?.managers?.asset as Partial<FailingAssets> | undefined;
  return failed?.size && assets?.withFailed ? assets.withFailed(failed, work) : work();
}

/** The plugin's asset manager, as a load of a document uses it. */
interface FailingAssets {
  withFailed<T>(failed: ReadonlyMap<string, Error>, work: () => Promise<T>): Promise<T>;
}

/** The effects that change nothing of the scene. */
const ReadEffects = new Set<string | undefined>(['read', 'output']);

/** The words of the scene now, for a compile. */
export const wordsIn = (ctx: StructExtensionContext, names: NamesModel) =>
  scriptWords(ctx, (name) => refOf(sceneOf(ctx), names.value, name));

export const filesOf = (args: { readonly files?: readonly ScriptFile[] }) =>
  new Map((args.files ?? []).map((f) => [f.name, f]));

/** The host of one run, in its group. */
export function hostIn(
  ctx: StructExtensionContext,
  names: NamesModel,
  args: { readonly files?: readonly ScriptFile[]; readonly folder?: string },
  runInGroup: RunInGroup,
  signal: AbortSignal,
  options: StructRunOptions,
): { readonly ops: Ops; readonly host: StructScriptHost } {
  const engine = Engines.get(ctx.models);
  if (!engine) throw codedError('command-language.failed', 'The command language is not loaded.');
  const ops = new Ops(engine, sceneOf(ctx), names, runInGroup, ctx.config);
  const added: AddedPort = {
    words: wordsIn(ctx, names),
    models: ctx.models as never,
    targets: ctx.targets,
    signal: options.signal ?? signal,
    warn: (text) => ctx.models.log.write({ text, kind: 'warning', source: 'script' }),
    calls: ctx.runs.calls,
    reads: (id) => ReadEffects.has((ctx.commands.registered(id) as { effect?: string } | undefined)?.effect),
    waits: (label) => options.onProgress?.({ current: 0, max: 0, label }),
  };
  // beside the group, whose first failed run ends it
  const plan = (what: object) =>
    ctx.commands.run('export.image', what, {
      dryRun: true,
      quiet: true,
      // the run's own, not a caller's group's: refused, it would end that
      signal,
      ...(options.origin ? { origin: options.origin } : {}),
      ...(options.scope ? { scope: options.scope } : {}),
    });
  const host = new StructScriptHost(ops, filesOf(args), scriptTexts(args.files ?? []), added, plan, args.folder);
  host.readsAsFile = options.scope?.origin === 'file';
  // (a viewer's own: a panel alone in a page brings `view.open`, and takes no file)
  host.opensFiles = ctx.commands.registered('view.show-tabs') !== undefined;
  return { ops, host };
}

/** What a text whose group failed is refused with: its line, and what was undone. */
export function failureOf(
  source: string,
  outcome: ScriptResult | undefined,
  why: string,
  host?: StructScriptHost,
): Error {
  const found = outcome?.diagnostics.find((x) => x.severity === 'error');
  // a line the group stopped (its run aborted) says why the group failed (a read the scope refused)
  const isStopped = found?.message === 'Aborted.' && !!why && why !== 'Aborted.';
  const { message: says, hint } = (isStopped && host?.unread?.(why)) || { message: why, hint: found?.hint };
  const d = isStopped ? { ...found, message: says, ...(hint ? { hint } : {}) } : found;
  const ran = outcome?.ran ?? 0;
  const undone = ran
    ? ` The ${ran === 1 ? 'line' : `${ran} lines`} before ${ran === 1 ? 'it was' : 'it were'} undone.`
    : '';
  const message = d ? `${formatDiagnostic(source, { ...d, hint: undefined })}${undone}` : why;
  const failure = codedError('command-language.failed', message, undefined, undefined, {
    outputs: outcome?.outputs ?? [],
    ran,
    diagnostics: d ? outcome!.diagnostics.map((x) => (x === found ? d : x)) : (outcome?.diagnostics ?? []),
  } satisfies ScriptRunValue);
  // the outcome's `hint` (ui's `run` reads it off the error)
  return d?.hint ? Object.assign(failure, { hint: d.hint }) : failure;
}
