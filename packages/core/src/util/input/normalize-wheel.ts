/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A wheel event's spins and deltas, normalized across browsers and delta modes (the input observer's wheel)

/** The pixel delta of one wheel notch, where a browser sends both (`wheelDelta` 120 with `deltaY` 100) */
const PIXELS_PER_NOTCH = 100;

// Adapted from https://stackoverflow.com/a/30134826
// License: https://creativecommons.org/licenses/by-sa/3.0/
export function normalizeWheel(event: any) {
  // Reasonable defaults
  const PIXEL_STEP = 10;
  const LINE_HEIGHT = 40;
  const PAGE_HEIGHT = 800;
  let spinX = 0,
    spinY = 0,
    dx = 0,
    dy = 0,
    dz = 0; // pixelX, pixelY, pixelZ

  // Legacy
  if ('detail' in event) {
    spinY = event.detail;
  }
  if ('wheelDelta' in event) {
    spinY = -event.wheelDelta / 120;
  }
  if ('wheelDeltaY' in event) {
    spinY = -event.wheelDeltaY / 120;
  }
  if ('wheelDeltaX' in event) {
    spinX = -event.wheelDeltaX / 120;
  }

  // side scrolling on FF with DOMMouseScroll
  if ('axis' in event && event.axis === event.HORIZONTAL_AXIS) {
    spinX = spinY;
    spinY = 0;
  }

  dx = spinX * PIXEL_STEP;
  dy = spinY * PIXEL_STEP;

  if ('deltaY' in event) {
    dy = event.deltaY;
  }
  if ('deltaX' in event) {
    dx = event.deltaX;
  }
  if ('deltaZ' in event) {
    dz = event.deltaZ;
  }

  if ((dx || dy || dz) && event.deltaMode) {
    if (event.deltaMode === 1) {
      // delta in LINE units
      dx *= LINE_HEIGHT;
      dy *= LINE_HEIGHT;
      dz *= LINE_HEIGHT;
    } else {
      // delta in PAGE units
      dx *= PAGE_HEIGHT;
      dy *= PAGE_HEIGHT;
      dz *= PAGE_HEIGHT;
    }
  }

  // Fall-back if spin cannot be determined
  if (dx && !spinX) {
    spinX = dx < 0 ? -1 : 1;
  }
  if (dy && !spinY) {
    spinY = dy < 0 ? -1 : 1;
  }

  // a pixel delta at its size: the spin's fall-back above makes a trackpad's 4 px a whole notch
  const pixels = !event.deltaMode;
  const pixelSpinX = pixels && 'deltaX' in event ? event.deltaX / PIXELS_PER_NOTCH : spinX;
  const pixelSpinY = pixels && 'deltaY' in event ? event.deltaY / PIXELS_PER_NOTCH : spinY;

  return { spinX, spinY, pixelSpinX, pixelSpinY, dx, dy, dz };
}
