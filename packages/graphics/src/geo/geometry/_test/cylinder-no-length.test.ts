/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { MeshBuilder } from '../mesh/mesh-builder.js';
import {
  addCylinder,
  addCylinderFromRay3D,
  addDoubleCylinder,
  addFixedCountDashedCylinder,
  addSimpleCylinder,
} from '../mesh/builder/cylinder.js';

const p = Vec3.create(1, 2, 3);
const q = Vec3.create(1, 2, 4);
const shift = Vec3.create(0.1, 0, 0);
const props = { radiusTop: 0.2, radiusBottom: 0.2, radialSegments: 8, topCap: true, bottomCap: true };

type Add = (state: MeshBuilder.State) => void;
const cases: [name: string, none: Add, some: Add][] = [
  ['addCylinder', (s) => addCylinder(s, p, p, 1, props), (s) => addCylinder(s, p, q, 1, props)],
  ['addCylinder, a scale of 0', (s) => addCylinder(s, p, q, 0, props), (s) => addCylinder(s, p, q, 0.5, props)],
  ['addSimpleCylinder', (s) => addSimpleCylinder(s, p, p, props), (s) => addSimpleCylinder(s, p, q, props)],
  [
    'addCylinderFromRay3D',
    (s) => addCylinderFromRay3D(s, { origin: p, direction: Vec3() }, 1, props),
    (s) => addCylinderFromRay3D(s, { origin: p, direction: Vec3.unitZ }, 1, props),
  ],
  [
    'addDoubleCylinder',
    (s) => addDoubleCylinder(s, p, p, 1, shift, props),
    (s) => addDoubleCylinder(s, p, q, 1, shift, props),
  ],
  [
    'addFixedCountDashedCylinder',
    (s) => addFixedCountDashedCylinder(s, p, p, 1, 3, true, props),
    (s) => addFixedCountDashedCylinder(s, p, q, 1, 3, true, props),
  ],
];

describe('a cylinder of no length', () => {
  it.each(cases)('adds no vertex and warns of nothing: %s', (_, none, some) => {
    const warn = vi.spyOn(console, 'warn').mockImplementation(() => {});
    const state = MeshBuilder.createState(256, 256);
    none(state);
    expect(state.vertices.elementCount).toBe(0);
    expect(state.indices.elementCount).toBe(0);
    expect(warn).not.toHaveBeenCalled();
    some(state);
    expect(state.vertices.elementCount).toBeGreaterThan(0);
  });
});
