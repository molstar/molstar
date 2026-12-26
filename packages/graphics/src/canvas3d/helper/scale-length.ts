/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a scale says, whoever draws it (the canvas's `ScaleLine`, a page's own bar): how long a pixel is, a length in
// words. No drawing code is imported.

import { Vec3 } from '@molstar/core/math/linear-algebra';
import { Camera, type ICamera } from '../camera.js';
import { Viewport } from '../camera/util.js';

const tmpFrame = Viewport.zero();

/** The unit a length is shown in; `auto`: by its size (`formatLength`) */
export const LengthUnits = {
  auto: 'Automatic',
  angstrom: 'Å',
  nanometer: 'nm',
};
export type LengthUnit = keyof typeof LengthUnits;

/** The world size of a CSS pixel at the camera's target */
export function worldPerPixel(camera: ICamera, pixelRatio: number) {
  const { position, target, fov } = camera.state;
  // the frame the field of view spans, not just its drawn part
  const cssHeight = Camera.getFrame(tmpFrame, camera).height / pixelRatio;
  return (2 * Math.tan(fov / 2) * Vec3.distance(position, target)) / cssHeight;
}

/** A length in Å as the label shows it, in `unit`; `auto`: Å below 1000 Å, nm below 10000 Å, µm above */
export function formatLength(angstrom: number, unit: LengthUnit = 'auto') {
  const [value, symbol] =
    unit === 'angstrom' || (unit === 'auto' && angstrom < 1000)
      ? [angstrom, 'Å']
      : unit === 'nanometer' || angstrom < 10000
        ? [angstrom / 10, 'nm']
        : [angstrom / 1e4, 'µm'];
  // as written, without float noise (0.30000000000000004)
  return `${Number.parseFloat(value.toPrecision(6))} ${symbol}`;
}
