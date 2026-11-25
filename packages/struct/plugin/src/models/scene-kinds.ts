/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The built-in scene kinds (plugin › Scene › Kinds): which engine cells become which nodes. A cell no kind matches is
// plumbing and hidden (data, parse, trajectory, model, a conformation transform, custom properties).

import type { CellView, SceneKind } from './scene-types.js';

/** The engine's built-in transformer ids the kinds match on. */
export const EngineTransformers = {
  structureFromModel: 'ms-plugin.structure-from-model',
  structureFromTrajectory: 'ms-plugin.structure-from-trajectory',
  modelFromTrajectory: 'ms-plugin.model-from-trajectory',
  component: 'ms-plugin.structure-component',
  structureRepresentation: 'ms-plugin.structure-representation-3d',
  volumeRepresentation: 'ms-plugin.volume-representation-3d',
  transformConformation: 'ms-plugin.transform-structure-conformation',
} as const;

/** The engine's object type names the kinds match on. */
export const EngineObjectTypes = {
  structure: 'Structure',
  structureRepresentation: 'Structure 3D',
  volume: 'Volume',
  volumeRepresentation: 'Volume 3D',
  shapeRepresentation: 'Shape 3D',
  particleList: 'Particle List',
  particleRepresentation: 'Particle 3D',
} as const;

const MeasurementTransformers = new Set(
  ['distance', 'angle', 'dihedral', 'label', 'orientation', 'plane'].map(
    (m) => `ms-plugin.structure-selections-${m}-3d`,
  ),
);

/** A structure: the model as is, an assembly, symmetry mates (the structure cell's params), a root. */
export const StructureKind: SceneKind = {
  kind: 'structure',
  match: (c) =>
    c.transformer === EngineTransformers.structureFromModel ||
    c.transformer === EngineTransformers.structureFromTrajectory,
  parent: () => undefined,
  label: (c) => c.objectLabel,
};

/** A component, in its structure's Components group. */
export const ComponentKind: SceneKind = {
  kind: 'component',
  group: 'components',
  match: (c) => c.transformer === EngineTransformers.component,
  parent: (c) => c.structureRef ?? 'skip-to-parent',
  label: (c) => (c.params as { label?: string }).label || c.objectLabel || 'Component',
};

/** A structure representation, under its component (or its structure). */
export const RepresentationKind: SceneKind = {
  kind: 'representation',
  match: (c) => c.transformer === EngineTransformers.structureRepresentation,
  parent: () => 'skip-to-parent',
  label: (c) => c.objectLabel,
};

/** A measurement: in the Measurements root group. */
export const MeasurementKind: SceneKind = {
  kind: 'measurement',
  match: (c) => MeasurementTransformers.has(c.transformer),
  parent: () => undefined,
  label: (c) => c.objectLabel,
};

/** A volume, a root; one node per volume. */
export const VolumeKind: SceneKind = {
  kind: 'volume',
  match: (c) => c.objectType === EngineObjectTypes.volume,
  parent: () => undefined,
  label: (c) => c.objectLabel,
};

export const VolumeRepresentationKind: SceneKind = {
  kind: 'volume-representation',
  match: (c) => c.transformer === EngineTransformers.volumeRepresentation,
  parent: () => 'skip-to-parent',
  label: (c) => c.objectLabel,
};

/** A shape, a root (measurements, matched first, are shapes too). */
export const ShapeKind: SceneKind = {
  kind: 'shape',
  match: (c) => c.objectType === EngineObjectTypes.shapeRepresentation,
  parent: () => undefined,
  label: (c) => c.objectLabel,
};

export const ParticlesKind: SceneKind = {
  kind: 'particles',
  match: (c) => c.objectType === EngineObjectTypes.particleList,
  parent: () => undefined,
  label: (c) => c.objectLabel,
};

export const ParticlesRepresentationKind: SceneKind = {
  kind: 'particles-representation',
  match: (c) => c.objectType === EngineObjectTypes.particleRepresentation,
  parent: () => 'skip-to-parent',
  label: (c) => c.objectLabel,
};

/**
 * The built-in kinds, in the order they are tried: the first that matches a cell wins; a registered kind is tried
 * before them (an extension refines a built-in).
 */
export const BuiltInSceneKinds: readonly SceneKind[] = [
  StructureKind,
  ComponentKind,
  RepresentationKind,
  MeasurementKind,
  VolumeKind,
  VolumeRepresentationKind,
  ParticlesKind,
  ParticlesRepresentationKind,
  ShapeKind,
];

/** The first kind of `kinds` that matches `cell`, or undefined (plumbing). */
export function matchKind(kinds: readonly SceneKind[], cell: CellView): SceneKind | undefined {
  for (let i = 0; i < kinds.length; i++) if (kinds[i].match(cell)) return kinds[i];
  return undefined;
}
