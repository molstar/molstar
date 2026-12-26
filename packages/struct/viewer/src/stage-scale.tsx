/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The scale over the canvas (viewer › Stage, The scale bar): the page's own, told by the camera model, on and as long
// as the device's setting of the canvas's line says.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { sameShallow } from '@molstar/core/util/object';
import { formatLength, type LengthUnit } from '@molstar/graphics/canvas3d/helper/scale-length';
import type { StructPlugin } from '@molstar/struct-plugin';
import { ScaleBar, type ScaleBarProps } from '@molstar/ui/components/scale-bar/scale-bar';
import { type Child, onCleanup, Show } from '@molstar/ui/dom';
import type { FrameModels } from './pieces.js';

interface ScaleSetting {
  readonly maxWidth: number;
  readonly unit: LengthUnit;
}

/** Something is loaded. */
const isLoaded = (plugin: StructPlugin) => derive(plugin.models.scene.roots, (roots) => roots.length > 0);

/**
 * Something is loaded or being loaded: the bottom row keeps the places of what comes with it (viewer › Stage, The scale
 * bar), else it moves that load's ✕ from under the pointer.
 */
export function placesKept(plugin: StructPlugin): ReadonlyState<boolean> {
  return derive(
    [plugin.models.scene.roots, plugin.models.loads.state],
    (roots, loads) => roots.length > 0 || loads.some((l) => l.state !== 'failed'),
  );
}

/** The device's setting of the scale; `undefined`: off, or not `on` (by default: nothing is loaded to measure). */
export function scaleSetting(
  plugin: StructPlugin,
  on: ReadonlyState<boolean> = isLoaded(plugin),
): ReadonlyState<ScaleSetting | undefined> {
  return derive(
    [plugin.models.settings.device, on],
    (device, isOn): ScaleSetting | undefined => {
      const scale = (device.cameraHelper as { scale?: { name: string; params: Partial<ScaleSetting> } }).scale;
      if (scale?.name !== 'on' || !isOn) return undefined;
      return { maxWidth: scale.params.maxWidth ?? 120, unit: scale.params.unit ?? 'auto' };
    },
    (a, b) => a === b || (!!a && !!b && sameShallow(a, b)),
  );
}

/**
 * How long a length is at the camera's target, anywhere in the page (a host that places it itself turns the bottom
 * row's off, `viewerSpec.bottomRow.scale`). The canvas's own line is not drawn while one is mounted.
 */
export function StructScale(props: { plugin: StructPlugin; align?: ScaleBarProps['align'] }) {
  return <ScaleOnPage plugin={props.plugin}>{(m) => <ScaleBar {...m} align={props.align} />}</ScaleOnPage>;
}

/** The scale drawn by `children` while it is on, in place of the canvas's own line. */
export function ScaleOnPage(props: { plugin: StructPlugin; children: (m: FrameModels['core.frame.scale']) => Child }) {
  const { plugin } = props;
  onCleanup(plugin.models.canvas.showScaleOnPage());
  return (
    <Show when={scaleSetting(plugin)}>
      {({ maxWidth, unit }) =>
        props.children({ perPixel: plugin.models.camera.perPixel(), format: (v) => formatLength(v, unit), maxWidth })
      }
    </Show>
  );
}
