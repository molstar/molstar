/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StateTransform, StateTree } from '@molstar/core/state';
import { PluginCommands } from '@molstar/engine/commands';
import type { PluginContext } from '@molstar/engine/context';
import { PluginStateObject as SO } from '@molstar/engine/state/objects';
import { canonicalJsonString } from '@molstar/mvs-builder/json';
import { createPluginStateSnapshotCamera } from '../camera.js';
import { stringHash } from '../helpers/utils.js';
import type { MolstarLoadingContext } from '../load.js';
import type { SaidCamera } from './record.js';

// The camera a document names (`load.md §7`, The camera): applied when it is said differently, once there is a canvas
// and what it looks at.

type How = 'apply' | 'orientation';

/** What the document says of the camera: its node, or what it focuses with all that is above it; '' names none. */
export function cameraDigest(context: MolstarLoadingContext, serialized: StateTree.Serialized): string {
  const { cameraParams, focuses } = context.camera;
  if (cameraParams) return stringHash(canonicalJsonString(cameraParams as never));
  if (!focuses.length) return '';
  const known = new Map(serialized.transforms.map((t) => [t.ref, t]));
  const above = (ref: StateTransform.Ref): string[] => {
    const out: string[] = [];
    for (let t = known.get(ref); t && t.parent !== t.ref; t = known.get(t.parent)) out.push(t.ref, t.version);
    return out;
  };
  return stringHash(
    canonicalJsonString(focuses.map((f) => [f.params, above(f.target?.ref as StateTransform.Ref)]) as never),
  );
}

/** Whether anything is drawn: a canvas takes no camera over an empty scene, and frames what comes into one. */
export function isAnythingDrawn(plugin: PluginContext): boolean {
  for (const cell of plugin.state.data.cells.values())
    if (!cell.state.isHidden && SO.isRepresentation3D(cell.obj)) return true;
  return false;
}

/** Whether the camera can be applied now: there is a canvas, something drawn, and what it looks at. */
export function canLook(plugin: PluginContext, context: MolstarLoadingContext): boolean {
  if (!plugin.canvas3d || !isAnythingDrawn(plugin)) return false;
  const { cameraParams, focuses } = context.camera;
  return !!cameraParams || focuses.every((f) => !f.target || !!plugin.state.data.cells.get(f.target.ref)?.obj);
}

/** The document's camera (a `camera` or a `focus` node), as a snapshot's (`PluginState.setSnapshot`). */
export async function look(plugin: PluginContext, context: MolstarLoadingContext, how: How): Promise<void> {
  const params = context.transition?.params;
  const camera = createPluginStateSnapshotCamera(plugin, context, {
    incomingTransitionDurationMs: params?.duration_ms ?? 0,
    ignoreCameraOrientation: how === 'orientation',
  })!;
  const move = {
    durationMs: camera.transitionDurationInMs,
    easing: params?.easing ?? undefined,
    trajectory: params?.trajectory ?? undefined,
  };
  if (camera.current) await PluginCommands.Camera.Reset(plugin, { snapshot: camera.current, ...move });
  else if (camera.focus) await PluginCommands.Camera.FocusObject(plugin, { ...camera.focus, ...move });
}

/** What of the camera is due after a document says `digest`, having said `last`. */
export function cameraDue(
  last: SaidCamera | undefined,
  digest: string,
  how: How | 'keep' | undefined,
): How | undefined {
  if (!digest || how === 'keep') return undefined;
  if (how) return how;
  return last?.due ?? (last?.digest === digest ? undefined : 'apply');
}
