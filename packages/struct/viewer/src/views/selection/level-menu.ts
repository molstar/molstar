/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a click on the canvas picks (viewer › Stage, the level menu): the toolbar's Select button and the Selection
// panel in a page read the same.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import type { Granularity, NodeKind, NodeLevel, StructPlugin } from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';
import type { MenuItem } from '@molstar/ui/components/context-menu/context-menu';
import type { IconName } from '@molstar/ui/components/icon/icon';

/** The picking levels the select button's menu offers (viewer › Stage), each with its icon. */
const Levels: readonly (readonly [Granularity, string, IconName])[] = [
  ['element', 'Atom', 'pick-atom'],
  ['residue', 'Residue', 'pick-residue'],
  ['chain', 'Chain', 'pick-chain'],
  ['entity', 'Entity', 'pick-entity'],
  ['model', 'Model', 'pick-model'],
  ['operator', 'Operator', 'copy'],
  ['structure', 'Structure', 'box'],
  // the level in every instance (v5's), under the heading "All instances", each with its own badge
  ['element-instances', 'Atom', 'pick-atom-instances'],
  ['residue-instances', 'Residue', 'pick-residue-instances'],
  ['chain-instances', 'Chain', 'pick-chain-instances'],
];

const isInstances = (g: Granularity) => g.endsWith('-instances');

/** The other kinds' levels (viewer › Stage, the level menu): each kind's own group, shown while one is in the scene. */
const KindLevelRows: readonly (readonly [NodeKind, string, readonly (readonly [NodeLevel, string, IconName])[]])[] = [
  [
    'volume',
    'Volume',
    [
      ['cell', 'Cell', 'square'],
      ['segment', 'Segment', 'layout-grid'],
      ['whole-volume', 'Whole volume', 'cloud'],
    ],
  ],
  [
    'shape',
    'Shape',
    [
      ['group', 'Group', 'circle'],
      ['instance', 'Instance', 'layers'],
      ['whole-shape', 'Whole shape', 'shapes'],
    ],
  ],
  [
    'particles',
    'Particles',
    [
      ['particle', 'Particle', 'circle'],
      ['whole-list', 'Whole list', 'sparkles'],
    ],
  ],
];

/**
 * The picking levels (viewer › Stage): the structure's, then a group per other kind in the scene (a volume's, a
 * shape's, a list's), one level kept per kind (`selection.set-granularity { kind, level }`).
 */
export function levelMenu(plugin: StructPlugin): ReadonlyState<readonly MenuItem[]> {
  const { scene } = plugin.models;
  const structure: MenuItem[] = Levels.map(([level, label, icon]) => ({
    id: level,
    label,
    icon,
    ...(isInstances(level)
      ? { group: 'instances', ...(level === 'element-instances' ? { heading: 'All instances' } : {}) }
      : {}),
    choice: true,
    command: 'selection.set-granularity',
    values: { level },
  }));
  const kindRows = new Map(
    KindLevelRows.map(([kind, heading, rows]) => [
      kind,
      rows.map(
        ([level, label, icon], i): MenuItem => ({
          id: `${kind}:${level}`,
          label,
          icon,
          group: kind,
          ...(i === 0 ? { heading } : {}),
          choice: true,
          command: 'selection.set-granularity',
          values: { kind, level },
        }),
      ),
    ]),
  );
  return derive(scene.roots, (roots) => {
    const present = new Set(roots.map((r) => r.kind));
    const others = KindLevelRows.flatMap(([kind]) => (present.has(kind) ? kindRows.get(kind)! : []));
    // with other kinds in the scene the structure's levels are a group of their own, headed
    if (!others.length) return structure;
    return [
      { ...structure[0], group: 'structure', heading: 'Structure' },
      ...structure.slice(1).map((r) => (r.group ? r : { ...r, group: 'structure' })),
      ...others,
    ];
  });
}

/** The structure's level now, by its icon and its word. */
export const levelIcon = (plugin: StructPlugin): ReadonlyState<IconName | undefined> =>
  derive(plugin.models.selection.granularity, (g) => Levels.find(([l]) => l === g)?.[2]);
export const levelWord = (plugin: StructPlugin): ReadonlyState<string> =>
  derive(plugin.models.selection.granularity, (g) => Levels.find(([l]) => l === g)?.[1] ?? 'Residue');
