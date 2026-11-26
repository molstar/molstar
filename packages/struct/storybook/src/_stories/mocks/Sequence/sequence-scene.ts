/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Scene tree's nodes for this mock's structures, in the Scene mock's shape (`support/scene-mock/data.ts`; views.md,
// Scene): each structure with Entities, Components (with their representation and atoms), Other (unit cell, density
// streaming, extensions' rows), Focus and Measurements. The Sequence node is not a scene node here: its state is the
// mock's own (sequence-model.ts), drawn as a row among these. Fake data, nothing DOM.

import type { SceneNode } from '../../support/fake-plugin.js';
import type { StructureData } from './sequence-data.js';

const node = (x: Partial<SceneNode> & Pick<SceneNode, 'id' | 'kind' | 'label'>): SceneNode => ({
  tags: [],
  visible: true,
  state: 'ok',
  ...x,
});

/** A structure's components: label, representation, atoms (the fake's, summing to the structure's atoms). */
const components: Record<string, readonly (readonly [string, string, string])[]> = {
  s1: [
    ['Polymer', 'Cartoon', '1,486 atoms'],
    ['Ligand REA', 'Ball & stick', '44 atoms'],
    ['Water', 'Ball & stick', '112 atoms'],
  ],
  s2: [
    ['Polymer', 'Cartoon', '4,384 atoms'],
    ['Ligand HEM', 'Ball & stick', '172 atoms'],
    ['Water', 'Ball & stick', '223 atoms'],
  ],
  s3: [['Polymer', 'Cartoon', '3,341 atoms']],
  s4: [['Polymer', 'Cartoon', '602 atoms']],
  s5: [['Polymer', 'Cartoon', '2.4 M atoms']],
};

/** Entities besides the polymers' (the ligands and water of `components`). */
const otherEntities: Record<string, readonly (readonly [string, string])[]> = {
  s1: [
    ['Retinoic acid', '2 ligands'],
    ['Water', '112 waters'],
  ],
  s2: [
    ['Protoporphyrin IX', '4 ligands'],
    ['Water', '223 waters'],
  ],
};

const plural = (n: number, word: string) => `${n.toLocaleString('en-US')} ${word}${n === 1 ? '' : 's'}`;

/** The polymer entities of a structure: name and copies. */
export function polymerEntities(s: StructureData): { name: string; copies: number }[] {
  if (s.big) return s.big.entities.map((e) => ({ name: e.name, copies: e.chains }));
  const out = new Map<string, number>();
  for (const c of s.chains) out.set(c.entity, (out.get(c.entity) ?? 0) + 1);
  return [...out].map(([name, copies]) => ({ name, copies }));
}

/** The scene of the given structures, in load order. */
export function sceneOf(structures: readonly StructureData[]): SceneNode[] {
  return structures.flatMap((s) => {
    const entities = [
      ...polymerEntities(s).map(({ name, copies }) => [name, plural(copies, 'chain')] as const),
      ...(otherEntities[s.id] ?? []),
    ];
    const parts = components[s.id] ?? [];
    return [
      node({ id: s.id, kind: 'structure', label: s.label, facts: s.facts }),
      node({
        id: `${s.id}-entities`,
        kind: 'group',
        parent: s.id,
        label: 'Entities',
        facts: `${entities.length} ${entities.length === 1 ? 'entity' : 'entities'}`,
      }),
      ...entities.map(([label, facts], i) =>
        node({ id: `${s.id}-entity-${i}`, kind: 'component', parent: `${s.id}-entities`, label, facts }),
      ),
      node({
        id: `${s.id}-components`,
        kind: 'group',
        parent: s.id,
        label: 'Components',
        facts: plural(parts.length, 'component'),
      }),
      ...parts.map(([label, repr, atoms], i) =>
        node({
          id: `${s.id}-component-${i}`,
          kind: 'component',
          parent: `${s.id}-components`,
          label,
          facts: `${repr} · ${atoms}`,
        }),
      ),
      node({ id: `${s.id}-other`, kind: 'group', parent: s.id, label: 'Other' }),
      ...(
        [
          ['unit-cell', 'Unit cell'],
          ['density', 'Density streaming'],
          ['ext:membrane', 'Membrane'],
          ['ext:assembly-symmetry', 'Assembly symmetry'],
        ] as const
      ).map(([id, label]) =>
        node({
          id: `${s.id}-${id}`,
          kind: id.startsWith('ext:') ? (id as `ext:${string}`) : 'group',
          parent: `${s.id}-other`,
          label,
          visible: false,
        }),
      ),
      node({ id: `${s.id}-focus`, kind: 'group', parent: s.id, label: 'Focus', facts: 'none' }),
      node({ id: `${s.id}-measurements`, kind: 'measurement', parent: s.id, label: 'Measurements', facts: 'none' }),
    ];
  });
}
