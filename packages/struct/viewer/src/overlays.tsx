/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The canvas overlays (viewer › Places, Canvas overlay): each corner's extensions' overlays in ui's corner stack
// (corner-stack §1), after the corner's own chrome; the first `viewerSpec.overlay.maxPerCorner` (2; 1 on a narrow stage)
// shown, the rest behind the stack's "N more". An overlay shows while its `when` holds. Never in the image export (the
// export draws the engine's).

import { type ReadonlyState, State } from '@molstar/core/reactive';
import { type CornerPart, CornerStack } from '@molstar/ui/components/corner-stack/corner-stack';
import { type Child, getScope, onCleanup } from '@molstar/ui/dom';
import type { PanePort } from '@molstar/ui/shell/shell-model';
import { mountPlace, placeState } from './places.js';
import { around } from './around.js';
import type { BuiltInViewContext, CanvasOverlayPart, OverlayCorner } from './spec.js';
import { isCompact } from './compact.js';
import type { StructViewer } from './viewer.js';

/** A corner's overlays; nothing where none is contributed. */
export function CornerOverlays(props: {
  viewer: StructViewer;
  parts: readonly CanvasOverlayPart[];
  corner: OverlayCorner;
  max: ReadonlyState<number>;
  pane: PanePort;
}): Child {
  const { viewer, corner } = props;
  const context = (p: CanvasOverlayPart): BuiltInViewContext => ({
    shell: viewer.shell,
    ref: p.id,
    subject: new State<unknown>(undefined),
    focus: new State<string | undefined>(undefined),
    placement: 'stage',
    close() {},
    pane: props.pane,
    plugin: viewer.plugin,
    viewer,
    compact: isCompact(viewer.shell),
    around: around(viewer.shell, p.id),
  });
  const parts = props.parts
    .filter((p) => p.corner === corner)
    .map(
      (p): CornerPart => ({
        id: p.id,
        when: placeState(viewer.plugin, p, viewer),
        view: () => {
          const el = document.createElement('div');
          onCleanup(mountPlace(viewer.plugin, p.id, p.view, el, context(p), getScope()!));
          return el;
        },
      }),
    );
  return parts.length ? <CornerStack parts={parts} corner={corner} max={props.max} /> : null;
}
