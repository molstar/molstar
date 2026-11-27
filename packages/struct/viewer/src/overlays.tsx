/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The canvas overlays (viewer › Places, Canvas overlay): each corner's extensions' overlays, stacked after the corner's
// own chrome; the first `viewerSpec.overlay.maxPerCorner` (2; 1 on a narrow stage) shown, the rest behind the corner's
// "N more" button. An overlay shows while its `when` holds. Never in the image export (the export draws the engine's).

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { type Child, For, getScope, onCleanup, Show } from '@molstar/ui/dom';
import type { PanePort } from '@molstar/ui/shell/shell-model';
import { mountPlace, placeState } from './places.js';
import type { CanvasOverlayPart, OverlayCorner, StructViewContext } from './spec.js';
import type { StructViewer } from './viewer.js';

/** What a corner shows now: the overlays whose `when` holds, the first `max` of them, how many wait behind More. */
export function cornerOverlays(
  viewer: StructViewer,
  parts: readonly CanvasOverlayPart[],
  corner: OverlayCorner,
  max: ReadonlyState<number>,
  expanded: ReadonlyState<boolean>,
): ReadonlyState<{ readonly shown: readonly CanvasOverlayPart[]; readonly more: number; readonly fewer: boolean }> {
  const mine = parts.filter((p) => p.corner === corner);
  const whens = mine.map((p) => placeState(viewer.plugin, p.id, p.when && (() => p.when!(viewer))) ?? new State(true));
  return derive([max, expanded, ...whens] as ReadonlyState<unknown>[], (m, open, ...on) => {
    const live = mine.filter((_, i) => on[i] === true);
    const n = open ? live.length : Math.max(0, m as number);
    // "Fewer" only while more than the cap show
    return {
      shown: live.slice(0, n),
      more: live.length - Math.min(n, live.length),
      fewer: !!open && live.length > (m as number),
    };
  });
}

/** A corner's overlays, each its part's view, then "N more" when some wait. */
export function CornerOverlays(props: {
  viewer: StructViewer;
  parts: readonly CanvasOverlayPart[];
  corner: OverlayCorner;
  max: ReadonlyState<number>;
  pane: PanePort;
}): Child {
  const { viewer, corner } = props;
  if (!props.parts.some((p) => p.corner === corner)) return null;
  const expanded = new State(false);
  const now = cornerOverlays(viewer, props.parts, corner, props.max, expanded);
  const context = (p: CanvasOverlayPart): StructViewContext => ({
    shell: viewer.shell,
    ref: p.id,
    subject: new State<unknown>(undefined),
    focus: new State<string | undefined>(undefined),
    placement: 'stage',
    close() {},
    pane: props.pane,
    plugin: viewer.plugin,
    viewer,
  });
  return (
    <div
      data-struct-overlays={corner}
      style={`display: grid; gap: var(--msui-space-1); justify-items: ${corner.endsWith('right') ? 'end' : 'start'}; pointer-events: auto;`}
    >
      <For each={derive(now, (n) => n.shown)} by={(p) => p.id}>
        {(p) => {
          const el = document.createElement('div');
          el.setAttribute('data-struct-overlay', p.id);
          onCleanup(mountPlace(viewer.plugin, p.id, p.view, el, context(p), getScope()!));
          return el;
        }}
      </For>
      <Show when={derive(now, (n) => (n.more > 0 ? n.more : n.fewer ? -1 : 0))}>
        {(more) => (
          <Button variant="ghost" size="sm" pressed={expanded} onClick={() => expanded.set(!expanded.value)}>
            {more > 0 ? `${more} more` : 'Fewer'}
          </Button>
        )}
      </Show>
    </div>
  );
}
