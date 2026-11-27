/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Small particle lists made in code (plugin › Testing): a RELION STAR of picks, a Simularium trajectory in its JSON
// form; no file read, so the browser's stories load them too. A few hundred particles: the particle suites' memory
// rule is about their fixtures' size, these stay small.

/** A RELION STAR of `n` picks in one tomogram (`TS_01`), on a grid, each with its angles. */
export function picksStar(n: number): string {
  const lines = [
    'data_optics',
    'loop_',
    '_rlnOpticsGroup #1',
    '_rlnTomoTiltSeriesPixelSize #2',
    '0 10.000000',
    '',
    'data_particles',
    'loop_',
    '_rlnCoordinateX #1',
    '_rlnCoordinateY #2',
    '_rlnCoordinateZ #3',
    '_rlnAngleRot #4',
    '_rlnAngleTilt #5',
    '_rlnAnglePsi #6',
    '_rlnMicrographName #7',
    '_rlnOpticsGroup #8',
  ];
  for (let i = 0; i < n; i++) {
    const x = 20 + (i % 10) * 8;
    const y = 20 + (Math.floor(i / 10) % 10) * 8;
    const z = 20 + Math.floor(i / 100) * 8;
    lines.push(`${x} ${y} ${z} ${(i * 37) % 360} ${(i * 11) % 180} ${(i * 53) % 360} TS_01.mrc 0`);
  }
  return `${lines.join('\n')}\n`;
}

/** A Simularium trajectory (JSON) of `n` spheres of three agent types over `frames` frames, drifting along x. */
export function framesSimularium(n: number, frames: number): string {
  const types = ['actin', 'myosin', 'tropomyosin'];
  const bundleData = Array.from({ length: frames }, (_, f) => {
    const data: number[] = [];
    for (let i = 0; i < n; i++) {
      // vis type, instance, type, x, y, z, rotation, radius, no subpoints
      data.push(1000, i, i % types.length, (i % 10) * 6 - 27 + f * 2, Math.floor(i / 10) * 6 - 27, 0, 0, 0, 0, 2, 0);
    }
    return { frameNumber: f, time: f * 0.5, data };
  });
  return JSON.stringify({
    trajectoryInfo: {
      version: 3,
      timeUnits: { magnitude: 1, name: 'ns' },
      timeStepSize: 0.5,
      totalSteps: frames,
      spatialUnits: { magnitude: 1, name: 'nm' },
      size: { x: 100, y: 100, z: 100 },
      typeMapping: Object.fromEntries(types.map((name, i) => [`${i}`, { name, geometry: { displayType: 'SPHERE' } }])),
    },
    spatialData: { version: 1, msgType: 1, bundleStart: 0, bundleSize: frames, bundleData },
  });
}
