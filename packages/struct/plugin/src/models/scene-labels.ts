/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Ref, SceneNode } from './scene-types.js';

/**
 * "1CBS" and "1CBS (2)" (plugin › Scene › Naming, EC-32, EC-33): the view's label for each of `siblings`, the second
 * and later node of one label numbered in order. Computed, never stored, never used to address.
 */
export function sceneDisplayLabels(siblings: readonly SceneNode[]): ReadonlyMap<Ref, string> {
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
