/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A single piece of the frame in its spot (viewer › Composition, Pieces): the viewer's own, a host's view in its place,
// or nothing.

import { State } from '@molstar/core/reactive';
import { type Child, getScope, onCleanup } from '@molstar/ui/dom';
import { isCompact } from './compact.js';
import type { FrameContext, FrameModels, FramePart } from './pieces.js';
import { mountPlace } from './part-view.js';
import type { StructViewer } from './viewer.js';

export type FramePieceId = keyof FrameModels;

/**
 * The piece `id` showing `model`: `own` draws the viewer's; a host's view that throws draws nothing, said once
 * (`struct.place.view-threw`). In the scope it is drawn in.
 */
export function framePiece<K extends FramePieceId>(
  viewer: StructViewer,
  id: K,
  model: FrameModels[K],
  own: () => Child,
): Child {
  const { pieces } = viewer.places;
  if (pieces.out(id)) return null;
  const view = (pieces.of(id) as FramePart<FrameModels[K]> | undefined)?.view;
  if (!view) return own();
  const el = document.createElement('div');
  el.setAttribute('data-struct-frame', id);
  const ctx: FrameContext<FrameModels[K]> = {
    ref: id,
    subject: new State<unknown>(undefined),
    focus: new State<string | undefined>(undefined),
    placement: 'stage',
    close() {},
    plugin: viewer.plugin,
    viewer,
    compact: isCompact(viewer.shell),
    model,
  };
  onCleanup(mountPlace(viewer.plugin, id, view, el, ctx, getScope()!));
  return el;
}
