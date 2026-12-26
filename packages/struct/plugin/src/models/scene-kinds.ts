/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The built-in scene kinds (plugin › Scene › Kinds): which engine cells become which nodes. A cell no kind matches is
// plumbing and hidden (data, parse, trajectory, model, a conformation transform, custom properties).

import type { StateObjectCell } from '@molstar/core/state';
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
  particlesRepresentation: 'ms-plugin.particles-representation-3d',
  particlesUnitCell: 'ms-plugin.particle-list-unitcell-3d',
  particlesFromTrajectory: 'ms-plugin.particle-list-from-trajectory',
  particlesTilesView: 'ms-plugin.particle-tiles-view',
} as const;

/**
 * The volume and particle-list decorators (a transform, a color volume, custom properties, targets): what they make
 * is the same map or list, so they are plumbing under its node, never a second node.
 */
export const NodeDecorators: ReadonlySet<string> = new Set([
  'ms-plugin.volume-transform',
  'ms-plugin.assign-color-volume',
  'ms-plugin.volume-instances',
  'ms-plugin.custom-volume-properties',
  'ms-plugin.transform-particle-list',
  'ms-plugin.particle-list-with-targets',
]);

/** A cell that is a volume node: a map, not a decorator over one. */
export function isVolumeNodeCell(cell: StateObjectCell): boolean {
  return cell.obj?.type.name === EngineObjectTypes.volume && !NodeDecorators.has(cell.transform.transformer.id);
}

/** A cell that is a particle-list node: a list, not a decorator over one. */
export function isParticlesNodeCell(cell: StateObjectCell): boolean {
  return cell.obj?.type.name === EngineObjectTypes.particleList && !NodeDecorators.has(cell.transform.transformer.id);
}

/** The engine's object type names the kinds match on. */
export const EngineObjectTypes = {
  structure: 'Structure',
  structureRepresentation: 'Structure 3D',
  trajectory: 'Trajectory',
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
  model: true,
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

/** A volume, a root; one node per volume (its decorators are plumbing). */
export const VolumeKind: SceneKind = {
  kind: 'volume',
  match: (c) => c.objectType === EngineObjectTypes.volume && !NodeDecorators.has(c.transformer),
  parent: () => undefined,
  label: (c) => c.objectLabel,
};

export const VolumeRepresentationKind: SceneKind = {
  kind: 'volume-representation',
  match: (c) => c.transformer === EngineTransformers.volumeRepresentation,
  parent: () => 'skip-to-parent',
  label: (c) => c.objectLabel,
};

/** A structure's unit cell: a shape its Scene row (Extras › Unit cell) owns, one per model (`structure.show-unit-cell`). */
export const UnitCellKind: SceneKind = {
  kind: 'shape',
  match: (c) =>
    c.transformer === 'ms-plugin.model-unitcell-3d' && c.objectType === EngineObjectTypes.shapeRepresentation,
  parent: () => undefined,
  label: (c) => c.objectLabel,
  model: true,
  owned: true,
  update: 'structure.update-unit-cell',
};

/** A shape, a root (measurements, matched first, are shapes too). */
export const ShapeKind: SceneKind = {
  kind: 'shape',
  match: (c) => c.objectType === EngineObjectTypes.shapeRepresentation,
  parent: () => undefined,
  label: (c) => c.objectLabel,
};

/** A particle list, a root; one node per list: the list cell's (its decorators are plumbing, plugin › Particles). */
export const ParticlesKind: SceneKind = {
  kind: 'particles',
  match: (c) => c.objectType === EngineObjectTypes.particleList && !NodeDecorators.has(c.transformer),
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
 * A list's cell (its box: eye, color, opacity), under the list; a shape otherwise, so matched before shapes. A list
 * without a cell (its cell's object the engine's `Null`: a load applies it to any list) has none: no row.
 */
export const ParticlesCellKind: SceneKind = {
  kind: 'particles-cell',
  match: (c) => c.transformer === EngineTransformers.particlesUnitCell && c.objectType !== 'Null',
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
  ParticlesCellKind,
  UnitCellKind,
  ShapeKind,
];

/** The first kind of `kinds` that matches `cell`, or undefined (plumbing). */
export function matchKind(kinds: readonly SceneKind[], cell: CellView): SceneKind | undefined {
  for (let i = 0; i < kinds.length; i++) if (kinds[i].match(cell)) return kinds[i];
  return undefined;
}
