/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The device's settings (plugin › Canvas › Look and device): `plugin.models.settings`'s `device` area, a preference,
// never in a session, never undone (`settings.set { area: 'device' }`). What the engine takes is applied to each view
// as it attaches and on each change; the backend, the power preference, XR, the frame-rate cap and drawing while
// hidden are the viewer's to apply (it makes the canvas and runs the loop).

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';

export const DeviceParams = {
  pixelScale: PD.Numeric(1, { min: 0.1, max: 2, step: 0.05 }),
  resolutionMode: PD.Select('auto', PD.arrayToOptions(['auto', 'scaled', 'native'] as const)),
  pickScale: PD.Numeric(0.25, { min: 0.1, max: 1, step: 0.05 }),
  backend: PD.Select('auto', PD.arrayToOptions(['auto', 'webgpu', 'webgl2', 'webgl1'] as const)),
  powerPreference: PD.Select('default', PD.arrayToOptions(['default', 'high-performance', 'low-power'] as const)),
  /** The engine's multi-sampling: off, on (when still), temporal. */
  antialiasing: PD.Select('temporal', PD.arrayToOptions(['off', 'on', 'temporal'] as const)),
  sampleCount: PD.Numeric(2, { min: 0, max: 5, step: 1 }),
  /** The engine's sharpening of a scaled or antialiased frame (v5's Advanced). */
  sharpening: PD.Boolean(false),
  /** How transparency is drawn: blended, weighted blended, depth peeling (v5's Advanced). */
  transparency: PD.Select('wboit', PD.arrayToOptions(['blended', 'wboit', 'dpoit'] as const)),
  /** Hierarchical Z-buffer occlusion culling (v5's Advanced). */
  hiZ: PD.Boolean(false),
  /** Progressive illumination's iterations per still frame (2^x). */
  illuminationBudget: PD.Numeric(5, { min: 0, max: 16, step: 1 }),
  /** 0: none. */
  frameRateCap: PD.Numeric(0, { min: 0, max: 240, step: 1 }),
  renderWhileHidden: PD.Boolean(false),
  xr: PD.Select('auto', PD.arrayToOptions(['auto', 'always', 'never'] as const)),
  rotateSpeed: PD.Numeric(5, { min: 1, max: 10, step: 1 }),
  zoomSpeed: PD.Numeric(7, { min: 1, max: 15, step: 1 }),
  /** Side-by-side stereo: the viewer's hardware (a headset, glasses), not the picture. */
  stereo: PD.Boolean(false),
  /** Camera moves are cuts (the person's setting; the platform's is the viewer's to pass). */
  reducedMotion: PD.Boolean(false),
};

export type DeviceSettings = PD.Values<typeof DeviceParams>;
