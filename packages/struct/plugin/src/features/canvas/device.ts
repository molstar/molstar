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
import type { Canvas3D, Canvas3DContext } from '@molstar/graphics/canvas3d/canvas3d';

export const DeviceParams = {
  pixelScale: PD.Numeric(1, { min: 0.1, max: 2, step: 0.05 }),
  resolutionMode: PD.Select('auto', PD.arrayToOptions(['auto', 'scaled', 'native'] as const)),
  pickScale: PD.Numeric(0.25, { min: 0.1, max: 1, step: 0.05 }),
  backend: PD.Select('auto', PD.arrayToOptions(['auto', 'webgpu', 'webgl2', 'webgl1'] as const)),
  powerPreference: PD.Select('default', PD.arrayToOptions(['default', 'high-performance', 'low-power'] as const)),
  /** The engine's multi-sampling: off, on (when still), temporal. */
  antialiasing: PD.Select('temporal', PD.arrayToOptions(['off', 'on', 'temporal'] as const)),
  sampleCount: PD.Numeric(2, { min: 0, max: 5, step: 1 }),
  /** Progressive illumination's iterations per still frame (2^x). */
  illuminationBudget: PD.Numeric(5, { min: 0, max: 16, step: 1 }),
  /** 0: none. */
  frameRateCap: PD.Numeric(0, { min: 0, max: 240, step: 1 }),
  renderWhileHidden: PD.Boolean(false),
  xr: PD.Select('auto', PD.arrayToOptions(['auto', 'always', 'never'] as const)),
  rotateSpeed: PD.Numeric(5, { min: 1, max: 10, step: 1 }),
  zoomSpeed: PD.Numeric(7, { min: 1, max: 15, step: 1 }),
  /** Camera moves are cuts (the person's setting; the platform's is the viewer's to pass). */
  reducedMotion: PD.Boolean(false),
};

export type DeviceSettings = PD.Values<typeof DeviceParams>;

/** What of the device's settings the engine takes, applied to a view's canvas and its context. */
export function applyDevice(canvas3d: Canvas3D, context: Canvas3DContext | undefined, d: DeviceSettings) {
  context?.setProps({ pixelScale: d.pixelScale, resolutionMode: d.resolutionMode, pickScale: d.pickScale });
  const p = canvas3d.props;
  canvas3d.setProps({
    multiSample: { ...p.multiSample, mode: d.antialiasing, sampleLevel: d.sampleCount },
    illumination: { ...p.illumination, maxIterations: d.illuminationBudget },
    trackball: { ...p.trackball, rotateSpeed: d.rotateSpeed, zoomSpeed: d.zoomSpeed },
  });
}
