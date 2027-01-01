/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The canvas's configuration (plugin › Canvas): `config.camera.*`, `config.canvas.*`, `config.illumination.*` and
// `config.export.*` in the plugin's configuration.

import type { EasingKind } from '@molstar/core/math/easing';
import { NamedSizes, type NamedSizeId } from '@molstar/ui/picture/size';
import { type CameraBindings, DefaultCameraBindings } from '../camera/keys.js';
import type { CanvasLookPatch } from './look.js';

/** The image sizes by name (`ImageRequest.size`), in pixels; `viewport` is the view's own. */
export type ImageSizeName = 'viewport' | NamedSizeId;

export interface CanvasConfig {
  readonly camera: {
    /** The camera history `camera.back` steps through, per view. */
    readonly historySize: number;
    /**
     * Added to a frame's radius as a fraction of it, on top of v5's margin (0: v5's framing); negative goes closer.
     * `camera.frame`'s own `padding` is used instead of it.
     */
    readonly framePadding: number;
    /** The size framing uses with no view attached. */
    readonly headlessSize: readonly [width: number, height: number];
    readonly transition: {
      /** A camera move's default duration (ms); 0 is a cut; a command's `durationMs` wins. */
      readonly durationMs: number;
      /** Every move a command makes; the engine's own default (linear) is never used. */
      readonly easing: EasingKind;
    };
    /** What moves the camera on the canvas: its drags, the wheel, its keys (the engine's, `camera/keys.ts`). */
    readonly bindings: CameraBindings;
  };
  readonly canvas: {
    /** The look a new view starts with: the engine's Canvas3D defaults, or a host's patch over them. */
    readonly lookDefaults: 'engine' | CanvasLookPatch;
  };
  readonly illumination: {
    /** The iterations an exported illuminated image waits for (a device setting's default). */
    readonly exportIterations: number;
  };
  readonly export: {
    readonly image: {
      /** The sizes offered by name, in pixels (`viewport`: the view's). */
      readonly sizes: Readonly<Record<NamedSizeId, readonly [number, number]>>;
      /**
       * The one bound: a frame's pixel count (RGBA costs 4 bytes a pixel before encoding). The default, 16384², is a
       * canvas's largest area (JPEG and WebP are encoded by one) and past most devices' render target: it tiles.
       */
      readonly maxPixels: number;
      /** A print size's resolution when it names none. */
      readonly dpi: number;
      /**
       * Render past the frame's edges, so that effects reading there see what lies outside the view (the engine's
       * `ImageParams.guardBand`): `off`, or `auto` as far as they reach (at most an eighth of the longer side).
       */
      readonly guardBand: 'off' | 'auto';
    };
    readonly tile: {
      /** The overlap of tiles, a floor: each effect's own kernel when wider. */
      readonly overlapPx: number;
      /** A cap on the render target's side below the device's (0: the device's); what the tiled tests set. */
      readonly maxTargetPx: number;
    };
    readonly crop: {
      /** The smallest side of a frame and of a crop. */
      readonly minPx: number;
      /**
       * Auto-crop's margin around what is drawn, a fraction of its box's size on each side, kept inside the frame: the
       * box never touches the picture's edge.
       */
      readonly autoMargin: number;
    };
    /** A second export while one runs: `wait` for it, or `refuse`. */
    readonly queue: 'wait' | 'refuse';
  };
}

export function DefaultCanvasConfig(): CanvasConfig {
  return {
    camera: {
      historySize: 20,
      framePadding: 0,
      headlessSize: [1024, 768],
      transition: { durationMs: 250, easing: 'cubic-in-out' },
      bindings: DefaultCameraBindings(),
    },
    canvas: { lookDefaults: 'engine' },
    illumination: { exportIterations: 128 },
    export: {
      image: {
        sizes: Object.fromEntries(NamedSizes.map((s) => [s.id, [s.width, s.height]])) as Record<
          NamedSizeId,
          [number, number]
        >,
        maxPixels: 16384 * 16384,
        dpi: 300,
        guardBand: 'off',
      },
      tile: { overlapPx: 64, maxTargetPx: 0 },
      crop: { minPx: 32, autoMargin: 0.05 },
      queue: 'wait',
    },
  };
}
