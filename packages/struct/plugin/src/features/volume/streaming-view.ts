/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Density streaming's view (plugin › Volumes › Streaming): the command's view words and v5's view params (a static
// box's corners, the radius, the camera's dynamic detail, auto's selection detail) over the engine's behavior params,
// a view switched to starting from the engine's own defaults, and their read back.

import { Vec3 } from '@molstar/core/math/linear-algebra';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Color } from '@molstar/core/util/color';
import { Volume as EngineVolume } from '@molstar/model/model/volume';
import { VolumeStreaming } from '@molstar/plugin/behavior/dynamic/volume-streaming/behavior';
import type { StructFeatureContext } from '../../spec.js';
import type { SetStreamingArgs, StreamingState } from './index.js';

export const ViewNames: Readonly<Record<NonNullable<SetStreamingArgs['view']>, VolumeStreaming.ViewTypes>> = {
  auto: 'auto',
  box: 'box',
  selection: 'selection-box',
  'camera-target': 'camera-target',
  cell: 'cell',
};

/** The streaming behavior's params with what the command asks over them. */
export function streamingParams(
  ctx: StructFeatureContext,
  current: VolumeStreaming.Params,
  args: SetStreamingArgs,
  engineView: (name: VolumeStreaming.ViewTypes) => object,
): VolumeStreaming.Params {
  const s = ctx.config.volume.streaming;
  const p = VolumeStreaming.copyParams(current);
  const entry = p.entry.params;
  // corners given are v5's static box (`box`)
  const viewArg = args.view ?? (args.box ? 'box' : undefined);
  if (viewArg !== undefined) {
    const name = ViewNames[viewArg];
    if (entry.view.name !== name) entry.view = { name, params: { ...engineView(name) } } as never;
  }
  const view = entry.view as { name: string; params: Record<string, unknown> & { radius?: number } };
  if ((view.name === 'auto' || view.name === 'selection-box') && 'radius' in view.params)
    view.params.radius = args.radius ?? view.params.radius ?? s.radius;
  // around the camera: v5's radius, relative to the field of view (0 to 1), and the least detail inside it
  if (view.name === 'camera-target') {
    if (args.radius !== undefined) view.params.radius = args.radius;
    if (args.dynamicDetail !== undefined) view.params.dynamicDetailLevel = args.dynamicDetail;
  }
  if (view.name === 'auto' && args.selectionDetail !== undefined)
    view.params.selectionDetailLevel = args.selectionDetail;
  if (view.name === 'box' && args.box) {
    view.params.bottomLeft = Vec3.create(args.box.min[0], args.box.min[1], args.box.min[2]);
    view.params.topRight = Vec3.create(args.box.max[0], args.box.max[1], args.box.max[2]);
  }
  if (args.detail !== undefined) entry.detailLevel = args.detail;
  if (args.channels) {
    const channels = { ...entry.channels } as Record<string, VolumeStreaming.ChannelParams>;
    for (const [name, c] of Object.entries(args.channels)) {
      if (!channels[name]) continue;
      // a level in σ, and v5's channel params (plugin › Volumes › Streaming)
      channels[name] = {
        ...channels[name],
        ...(c.level !== undefined ? { isoValue: EngineVolume.IsoValue.relative(c.level) } : {}),
        ...(c.color !== undefined ? { color: Color(c.color) } : {}),
        ...(c.opacity !== undefined ? { opacity: c.opacity } : {}),
        ...(c.wireframe !== undefined ? { wireframe: c.wireframe } : {}),
      };
    }
    entry.channels = channels as never;
  }
  return p;
}

/**
 * A view's params at v5's defaults (a view switched to): the engine's own (`VolumeStreaming.createEntryParams` for the
 * entry and the structure: the static box the structure's bounds, the details clamped to the server's), the radius
 * around a selection `config.volume.streaming.radius`.
 */
export function engineViewDefaults(ctx: StructFeatureContext, entryData: unknown, structure: unknown) {
  return (name: VolumeStreaming.ViewTypes): object => {
    const all = PD.getDefaultValues(
      VolumeStreaming.createEntryParams({
        entryData: entryData as never,
        defaultView: name,
        structure: structure as never,
      }),
    );
    const params = { ...(all.view.params as Record<string, unknown>) };
    if ((name === 'auto' || name === 'selection-box') && 'radius' in params)
      params.radius = ctx.config.volume.streaming.radius;
    return params;
  };
}

/** The engine's view names in the command's words (`selection-box` is `selection`). */
export const ViewWords: Readonly<Record<string, StreamingState['view']>> = {
  auto: 'auto',
  'selection-box': 'selection',
  'camera-target': 'camera-target',
  cell: 'cell',
  off: 'off',
  box: 'box',
};

/** The behavior's view as the engine keeps it. */
export interface StreamingView {
  readonly name: string;
  readonly params: {
    readonly radius?: number;
    readonly bottomLeft?: Vec3;
    readonly topRight?: Vec3;
    readonly dynamicDetailLevel?: number;
    readonly selectionDetailLevel?: number;
  };
}

/** A view read back in the command's words: its name, radius, a box's corners, its details. */
export function viewState(view: StreamingView): Partial<StreamingState> {
  const p = view.params;
  return {
    view: ViewWords[view.name] ?? 'auto',
    ...(p.radius !== undefined ? { radius: p.radius } : {}),
    ...(view.name === 'box' && p.bottomLeft && p.topRight
      ? { box: { min: [...p.bottomLeft], max: [...p.topRight] } }
      : {}),
    ...(p.dynamicDetailLevel !== undefined ? { dynamicDetail: p.dynamicDetailLevel } : {}),
    ...(p.selectionDetailLevel !== undefined ? { selectionDetail: p.selectionDetailLevel } : {}),
  };
}
