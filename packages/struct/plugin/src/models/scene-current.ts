/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ReadonlyState } from '@molstar/core/reactive';
import type { CurrentRule, Ref, SceneNode } from './scene-types.js';

/** What the current rule reads besides the scene: the selection model's (its focus, the structures it holds). */
export interface CurrentSources {
  readonly focused?: ReadonlyState<Ref | undefined>;
  readonly selection?: ReadonlyState<readonly Ref[]>;
}

/**
 * The current structures (plugin › Scene › Current, F-STRUCT-8): by `rule`, in order, the first that gives any of the
 * loaded structures: the structures a target names, the focused one, the ones holding the selection, every visible
 * one. With none visible, `visible` gives none.
 */
export function currentStructures(
  rule: readonly CurrentRule[],
  roots: readonly SceneNode[],
  inputs: { named?: readonly Ref[]; focused?: Ref; selection?: readonly Ref[] },
): { refs: readonly Ref[]; rule: CurrentRule } {
  const loaded = new Set<Ref>();
  for (const n of roots) if (n.kind === 'structure') loaded.add(n.id);
  for (const r of rule) {
    switch (r) {
      case 'named': {
        const refs = inputs.named?.filter((id) => loaded.has(id));
        if (refs?.length) return { refs, rule: r };
        break;
      }
      case 'focused':
        if (inputs.focused !== undefined && loaded.has(inputs.focused)) return { refs: [inputs.focused], rule: r };
        break;
      case 'selection': {
        const refs = inputs.selection?.filter((id) => loaded.has(id));
        if (refs?.length) return { refs, rule: r };
        break;
      }
      case 'visible':
        return { refs: roots.filter((n) => n.kind === 'structure' && n.visible).map((n) => n.id), rule: r };
    }
  }
  return { refs: [], rule: 'visible' };
}
