/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The canvas's scale bar declared to the stage (viewer › Stage › The scale bar; ui stage §2, Overlay boxes): the camera
// helper's scale line (`camera.helper.scale`, the device's `cameraHelper`) is drawn by the engine inside the canvas, so
// the stage cannot see it; its box goes to the stage as `scale-bar`, and the bottom row (the status, its notices, the
// row's bars, the toolbar) moves up clear of it at every width.

import { derive } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ScaleLineParams, type ScaleLineProps } from '@molstar/graphics/canvas3d/helper/scale-line';
import { Representation } from '@molstar/graphics/repr/representation';
import type { StructPlugin } from '@molstar/struct-plugin';
import type { StageModel, StageOverlayBox } from '@molstar/ui/stage/stage-model';
import { deviceValues } from '../edit-through.js';

/** The camera helper's scale (`camera.helper.scale`): on with its params, or off. */
export type ScaleOf = { readonly name: string; readonly params?: Partial<ScaleLineProps> };

/** The stage's id of the box. */
export const ScaleBarBoxId = 'scale-bar';

// The scale line's own geometry (graphics `canvas3d/helper/scale-line.ts`, not exported there): its end inward from the
// edges, its ticks' height, the label's gap above them; the label's height a line of its font size, with room.
const Margin = 16;
const TickHeight = 6;
const LabelGap = 3;
const LabelLine = 1.5;

/**
 * The box the scale line takes on a canvas of `width` × `height` CSS px (from its top left), its longest (`maxWidth`:
 * its length changes with the zoom, its box does not): the line, its ticks and its label above it, anchored as the
 * screen layer places it (`location`, its offsets). None while it is off or the canvas has no size.
 */
export function scaleBarBox(width: number, height: number, scale: ScaleOf | undefined): StageOverlayBox | undefined {
  if (!scale || scale.name !== 'on' || !(width > 0) || !(height > 0)) return undefined;
  const p = { ...PD.getDefaultValues(ScaleLineParams), ...scale.params };
  const side = Representation.screenAnchorSides(p.location);
  // the line's anchor, as the screen layer puts it (y up there; down here)
  const x =
    side.x === 0
      ? width / 2 + p.locationOffsetX
      : side.x < 0
        ? Margin + p.locationOffsetX
        : width - Margin - p.locationOffsetX;
  const y =
    side.y === 0
      ? height / 2 - p.locationOffsetY
      : side.y < 0
        ? height - Margin - p.locationOffsetY
        : Margin + p.locationOffsetY;
  // from its anchor toward the middle, or centred on it (an edge's middle)
  const left = side.x < 0 ? x : side.x > 0 ? x - p.maxWidth : x - p.maxWidth / 2;
  const above = TickHeight + LabelGap + p.labelSize * LabelLine;
  const below = p.lineWidth;
  return { x: left, y: y - above, width: p.maxWidth, height: above + below };
}

/**
 * Keeps the stage's `scale-bar` box current (ui stage §2): on each change of the stage's size, the device's camera
 * helper, an attached view or the canvas going quiet; `undefined` while it is not drawn (no view, off, the canvas faded
 * under the empty mark). Returns its stop, which takes the box back.
 */
export function followScaleBar(plugin: StructPlugin, stage: StageModel): () => void {
  const scale = derive(
    plugin.models.settings.device,
    (d) => (deviceValues(d).cameraHelper as { scale?: ScaleOf })?.scale,
  );
  const box = derive([stage.size, stage.quiet, plugin.views, scale], (size, quiet, views, sc) =>
    quiet || views.length === 0 ? undefined : scaleBarBox(size.width, size.height, sc),
  );
  // told now, then on each change (an equal box set anew changes nothing: the stage's)
  const sub = box.subscribe((b) => stage.setOverlayBox(ScaleBarBoxId, b));
  return () => {
    sub.unsubscribe();
    stage.setOverlayBox(ScaleBarBoxId, undefined);
  };
}
