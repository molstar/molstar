/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The inspector header's reset (styles §8.5): what of a node's params differs from its defaults, and the edits that
// put them back. A mapped param (the type, the size theme) keeps its choice and compares its case's params with that
// case's defaults: a reset never changes what the node is drawn as, only how. The colors are kept whole (`keep`): a look
// paints with its own palette, and the swatches are where colors change. Within a case, what decides what is drawn
// stays (`What`: a volume's isoValue, a level, a threshold: a map loads at 1.5σ against the isosurface's 2σ default);
// only how it looks is reset.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';

type Values = Readonly<Record<string, unknown>>;
type Mapped = { readonly name: string; readonly params: unknown };

/** Params that decide what is drawn, not how it looks: a reset keeps them (by name, in any case's group). */
export const What: ReadonlySet<string> = new Set(['isoValue', 'level', 'levels', 'threshold', 'cutoff']);

/** The edits (a top-level path and its default) that reset a node's params; none when nothing differs. */
export function resetEdits(
  params: PD.Params,
  values: Values | undefined,
  keep: readonly string[] = ['colorTheme'],
): { path: string; value: unknown }[] {
  if (!values) return [];
  const edits: { path: string; value: unknown }[] = [];
  for (const [k, p] of Object.entries(params)) {
    if (p.isHidden || p.type === 'value' || keep.includes(k) || !(k in values)) continue;
    const v = values[k];
    if (p.type === 'mapped') {
      const m = v as Mapped | undefined;
      if (!m || typeof m.name !== 'string') continue;
      const inner = p.map(m.name);
      // the case's defaults with what decides the drawing kept as it is
      const current = m.params as Values | undefined;
      const defaults =
        inner.type === 'group' && current && typeof inner.defaultValue === 'object'
          ? Object.fromEntries(
              Object.entries(inner.defaultValue as Values).map(([n, d]) => [
                n,
                What.has(n) && n in current ? current[n] : d,
              ]),
            )
          : inner.defaultValue;
      if (!PD.isParamEqual(inner, m.params, defaults))
        edits.push({ path: k, value: { name: m.name, params: defaults } });
    } else if (!PD.isParamEqual(p, v, p.defaultValue)) edits.push({ path: k, value: p.defaultValue });
  }
  return edits;
}
