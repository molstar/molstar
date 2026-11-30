/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Scene tree's words and icons (viewer › Scene): the sections by kind, the groups' and sections' labels and icons,
// a node's kind icon.

import type { SceneNode, SceneNodeKind } from '@molstar/struct-plugin';
import type { SceneGroup, SceneSection } from './scene-tree.js';

export const Sections: readonly (readonly [SceneSection, string, readonly SceneNodeKind[]])[] = [
  ['volumes', 'Volumes', ['volume']],
  ['particles', 'Particles', ['particles']],
  ['shapes', 'Shapes', ['shape']],
  ['measurements', 'Measurements', ['measurement']],
];

export const GroupLabels: Readonly<Record<SceneGroup, string>> = {
  trajectory: 'Trajectory',
  entities: 'Entities',
  sequence: 'Sequence',
  components: 'Components',
  other: 'Extras',
  frames: 'Frames',
};
export const SectionLabels: Readonly<Record<SceneSection, string>> = {
  ...(Object.fromEntries(Sections.map(([s, label]) => [s, label])) as Record<SceneSection, string>),
  focus: 'Focus',
};

export const GroupIcons: Readonly<Record<string, string>> = {
  trajectory: 'trajectory',
  entities: 'list',
  sequence: 'sequence',
  components: 'layers',
  other: 'folder-open',
  frames: 'trajectory',
  volumes: 'volume',
  particles: 'hexagon',
  shapes: 'shapes',
  measurements: 'ruler',
  focus: 'focus',
};

/** An Entities row's kind (no cell: its atoms by its id, plugin › Scene › Entities). */
export const isEntitiesRow = (kind: SceneNodeKind | undefined) =>
  kind === 'entity' || kind === 'chain' || kind === 'residue';

/** A node's kind icon (a representation's by its type, read from its label: the engine names it by its type). */
export function nodeIcon(n: SceneNode | undefined): string {
  switch (n?.kind) {
    case 'structure':
      return 'structure';
    case 'representation': {
      const l = n.label.toLowerCase();
      if (l.includes('cartoon')) return 'cartoon';
      if (l.includes('ball')) return 'ball-and-stick';
      if (l.includes('spacefill')) return 'spacefill';
      return l.includes('surface') ? 'surface' : 'shapes';
    }
    case 'entity':
      return 'pick-entity';
    case 'chain':
      return 'pick-chain';
    case 'residue':
      return 'ligand';
    case 'volume':
    case 'volume-representation':
      return 'volume';
    case 'density':
      return 'cloud';
    case 'density-channel':
      return 'surface';
    case 'measurement':
      return 'measure-distance';
    case 'shape':
      return 'shapes';
    case 'particles':
      return 'grip-vertical';
    case 'particles-representation':
      return 'spacefill';
    case 'particles-cell':
      return 'periodic-box';
    default:
      return 'box';
  }
}
