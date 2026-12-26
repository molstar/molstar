/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The legends of the themes in use (plugin › Themes › Legends): each color theme a visible representation of a
// structure is colored by, once per theme and params, with its legend over what those representations draw (the
// theme's table cut to it, or its gradient). What the viewer draws in the stage's corner; computed on read, again after
// the engine's data changed or a representation's legend was shown or hidden (`representation.set-legend`).

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { hashMurmur32o } from '@molstar/core/data/util/hash-functions';
import type { StructSceneModel } from '../../models/scene.js';
import type { Ref } from '../../models/scene-types.js';
import type { StructFeatureContext } from '../../spec.js';
import type { Legend } from './themes.js';

/** A legend of a theme in use: the theme, its label, where it is used, its legend. */
export interface ThemeLegend {
  /** `<theme>:<params hash>`: one per theme and params. */
  readonly id: string;
  readonly theme: string;
  readonly label: string;
  readonly structures: readonly Ref[];
  /** The representations colored by it whose legend shows (`representation.set-legend`). */
  readonly representations: readonly Ref[];
  /** Its entries over what those representations draw (`ThemeInfo.legend` with `drawn`). */
  readonly legend: Legend;
}

/** Themes with no legend worth a corner: one color, or the person's own. */
const Quiet = new Set(['uniform']);

/** A node and its scene ancestors are shown. */
function shown(scene: StructSceneModel, ref: Ref): boolean {
  for (let n = scene.get(ref); n; n = n.parent ? scene.get(n.parent) : undefined) if (!n.visible) return false;
  return true;
}

/**
 * The legends of the themes in use now, in the order first met (structures, then their representations); a
 * representation in `hidden` (its legend hidden by `representation.set-legend`) adds nothing, nor one not in `only`
 * (the ones shown by themselves). A legend with no entries is none.
 */
export function legendsNow(
  ctx: StructFeatureContext,
  hidden: ReadonlySet<Ref> = new Set(),
  only?: ReadonlySet<Ref>,
): ThemeLegend[] {
  const scene = ctx.models.scene;
  const cells = ctx.engine.state.data.cells;
  const out = new Map<string, { theme: string; params: object; structures: Ref[]; representations: Ref[] }>();
  for (const root of scene.roots.value) {
    if (root.kind !== 'structure') continue;
    for (const c of scene.children(root.id, 'components').value) {
      for (const r of scene.children(c.id).value) {
        if (r.kind !== 'representation' || hidden.has(r.id) || (only && !only.has(r.id)) || !shown(scene, r.id))
          continue;
        const theme = (cells.get(r.id)?.transform.params as { colorTheme?: { name: string; params: object } })
          ?.colorTheme;
        if (!theme || Quiet.has(theme.name)) continue;
        const id = `${theme.name}:${hashMurmur32o(theme.params ?? {})}`;
        const at = out.get(id) ?? {
          theme: theme.name,
          params: theme.params ?? {},
          structures: [],
          representations: [],
        };
        if (!at.structures.includes(root.id)) at.structures.push(root.id);
        at.representations.push(r.id);
        out.set(id, at);
      }
    }
  }
  const list: ThemeLegend[] = [];
  const catalog = ctx.models.themes.catalog.value;
  for (const [id, t] of out) {
    const info = catalog.find((i) => i.name === t.theme);
    const legend = info?.legend({ structures: t.structures, drawn: t.representations }, t.params);
    if (!info || !legend || legend.items.length === 0) continue;
    list.push({
      id,
      theme: t.theme,
      label: info.label,
      structures: t.structures,
      representations: t.representations,
      legend,
    });
  }
  return list;
}

/** `legendsNow`, again after each change of the engine's data or of the hidden legends. */
export function themeLegends(
  ctx: StructFeatureContext,
  hidden: ReadonlyState<ReadonlySet<Ref>>,
): ReadonlyState<readonly ThemeLegend[]> {
  return derive([ctx.engineData, hidden], (_, h) => legendsNow(ctx, h));
}

/** The legends of the representations in `own` alone: the ones shown by themselves while the others are off. */
export function ownLegends(
  ctx: StructFeatureContext,
  own: ReadonlyState<ReadonlySet<Ref>>,
): ReadonlyState<readonly ThemeLegend[]> {
  return derive([ctx.engineData, own], (_, o) => (o.size ? legendsNow(ctx, undefined, o) : []));
}
