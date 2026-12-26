/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { NamedStructure } from '../selection/where.js';
import type { StructSceneModel } from './scene.js';
import type { Ref, SceneNode } from './scene-types.js';

/**
 * "1CBS" and "1CBS (2)" (plugin › Scene › Naming, EC-32, EC-33): the view's label for each of `siblings`, the second
 * and later node of one label numbered in order. Structures of one name that show different models of their file are told
 * apart by those: "1GRM model 3". Computed, never stored, never used to address.
 */
export function sceneDisplayLabels(siblings: readonly SceneNode[]): ReadonlyMap<Ref, string> {
  return numbered(withModels(siblings));
}

/** The names with the model each shows, where that tells some of one name apart. */
function withModels(siblings: readonly SceneNode[]): readonly SceneNode[] {
  const shown = new Map<string, Set<number>>();
  for (const { label, modelNumber } of siblings)
    if (modelNumber) shown.set(label, (shown.get(label) ?? new Set()).add(modelNumber));
  if (![...shown.values()].some((models) => models.size > 1)) return siblings;
  return siblings.map((n) =>
    n.modelNumber && shown.get(n.label)!.size > 1 ? { ...n, label: `${n.label} model ${n.modelNumber}` } : n,
  );
}

function numbered(siblings: readonly SceneNode[]): ReadonlyMap<Ref, string> {
  const seen = new Map<string, number>();
  const taken = new Set<string>();
  for (const n of siblings) taken.add(n.label);
  const out = new Map<Ref, string>();
  for (const n of siblings) {
    const count = (seen.get(n.label) ?? 0) + 1;
    seen.set(n.label, count);
    if (count === 1) {
      out.set(n.id, n.label);
      continue;
    }
    // a suffix never makes a label another sibling already has ("A (2)" loaded beside two "A")
    let k = count;
    let label = `${n.label} (${k})`;
    while (taken.has(label)) label = `${n.label} (${++k})`;
    taken.add(label);
    seen.set(n.label, k);
    out.set(n.id, label);
  }
  return out;
}

/** The scene's structures with all that each is called by (plugin › Targets › Names of structures). */
export function namedStructures(scene: StructSceneModel): NamedStructure[] {
  const structures = scene.roots.value.filter((n) => n.kind === 'structure');
  const names = sceneDisplayLabels(structures);
  return structures.map(({ id, label }) => {
    const [number, entry] = [scene.numberOf(id), scene.structureData(id)?.models[0]?.entryId || undefined];
    const name = names.get(id) ?? label;
    return { ref: id, name, label, ...(number ? { number } : {}), ...(entry ? { entry } : {}) };
  });
}
