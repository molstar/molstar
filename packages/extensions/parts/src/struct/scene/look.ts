/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Mol*'s own look of a structure as a document's nodes (`_spec` §6): what the automatic preset would build, by the
// structure's size and kind, written out by name, so that a color of the page goes over it.

import type { StructPlugin } from '@molstar/struct-plugin';
import type { PartColor, Where } from '../parts.js';

interface LookNode {
  readonly where: Where;
  readonly type: string;
  readonly options: Readonly<Record<string, unknown>>;
  /** None: the type's own. */
  readonly color?: PartColor;
  readonly custom?: { readonly molstar_representation_params: object };
}

/** Mol*'s names of the types a look is made of, as MolViewSpec's. */
const Types: Readonly<Record<string, string>> = {
  cartoon: 'cartoon',
  'ball-and-stick': 'ball_and_stick',
  line: 'line',
  spacefill: 'spacefill',
  carbohydrate: 'carbohydrate',
};

/** Mol*'s thin sticks: a document's own are twice as thick, made to stand out. */
const Thin = { sizeFactor: 0.25, sizeAspectRatio: 0.73 };

export function lookOf(plugin: StructPlugin, ref: string): LookNode[] {
  const { presets, themes } = plugin.models;
  const facts = presets.facts(ref);
  // past this a cartoon is no longer a picture of the whole; as Mol*'s coarse surface, which is no preset to read
  if (facts.size === 'huge' || facts.size === 'gigantic') {
    const params =
      facts.size === 'gigantic'
        ? { traceOnly: !facts.coarse, radiusOffset: 2, smoothness: 1 }
        : { radiusOffset: facts.coarse ? 2 : 0, smoothness: 1 };
    const options = { surface_type: 'gaussian' };
    return [{ where: 'polymer', type: 'surface', options, custom: { molstar_representation_params: params } }];
  }
  const out: LookNode[] = [];
  for (const c of presets.build(ref, 'auto').nodes) {
    const query = String(c.params?.query);
    for (const r of c.children ?? []) {
      const p = r.params as {
        type: string;
        color?: string;
        colorParams?: object;
        typeParams?: Record<string, unknown>;
      };
      const type = Types[p.type];
      if (!type) continue;
      const { alpha, ...rest } = p.typeParams ?? {};
      const params = { ...(type === 'ball_and_stick' ? Thin : {}), ...rest };
      // (a theme an extension brings, where the page does not compose it: the type's own)
      const isThere = p.color && themes.catalog.value.some((t) => t.name === p.color);
      out.push({
        where: query,
        type,
        options: typeof alpha === 'number' ? { opacity: alpha } : {},
        ...(isThere ? { color: { theme: p.color!, ...(p.colorParams ? { params: p.colorParams } : {}) } } : {}),
        ...(Object.keys(params).length ? { custom: { molstar_representation_params: params } } : {}),
      });
    }
  }
  return out;
}
