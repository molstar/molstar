/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The legends of the themes in use (plugin › Themes › Legends): each color theme a visible representation of a
// structure is colored by, once per theme and params, with its legend (the theme's own: a table or a gradient). What
// the viewer draws in the stage's corner; computed on read, again after the engine's data changed.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { hashMurmur32o } from '@molstar/core/data/util/hash-functions';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { Unit } from '@molstar/model/model/structure/structure/unit';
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
  readonly legend: Legend;
}

/** Themes with no legend worth a corner: one color, or the person's own. */
const Quiet = new Set(['uniform']);

/** Themes whose table is by element: their legend lists the elements drawn, not the periodic table. */
const ByElement = new Set(['element-symbol']);

/** The common elements first in a legend by element (then the table's own order). */
const Common = ['C', 'N', 'O', 'S', 'P', 'H'];

const Elements = new WeakMap<Structure, ReadonlySet<string>>();

/** The element symbols of a structure's atoms (upper case, as the element theme's table), once per structure. */
export function elementsOf(structure: Structure): ReadonlySet<string> {
  let set = Elements.get(structure);
  if (set) return set;
  const found = new Set<string>();
  for (const unit of structure.units) {
    if (!Unit.isAtomic(unit)) continue;
    const symbols = unit.model.atomicHierarchy.atoms.type_symbol;
    const { elements } = unit;
    for (let i = 0, n = elements.length; i < n; i++) found.add(symbols.value(elements[i]).toUpperCase());
  }
  set = found;
  Elements.set(structure, set);
  return set;
}

/** A table by element cut to the elements drawn, the common ones first. */
function drawnElements(legend: Legend, present: ReadonlySet<string>): Legend {
  const items = legend.items.filter((i) => present.has(i.label.toUpperCase()));
  const rank = (label: string) => {
    const at = Common.indexOf(label.toUpperCase());
    return at < 0 ? Common.length : at;
  };
  // stable: the rest keep the table's order
  items.sort((a, b) => rank(a.label) - rank(b.label));
  return { ...legend, items };
}

/** A node and its scene ancestors are shown. */
function shown(scene: StructSceneModel, ref: Ref): boolean {
  for (let n = scene.get(ref); n; n = n.parent ? scene.get(n.parent) : undefined) if (!n.visible) return false;
  return true;
}

/** The legends of the themes in use now, in the order first met (structures, then their representations). */
export function legendsNow(ctx: StructFeatureContext): ThemeLegend[] {
  const scene = ctx.models.scene;
  const cells = ctx.engine.state.data.cells;
  const out = new Map<string, { theme: string; params: object; structures: Ref[]; elements?: Set<string> }>();
  for (const root of scene.roots.value) {
    if (root.kind !== 'structure') continue;
    for (const c of scene.children(root.id, 'components').value) {
      for (const r of scene.children(c.id).value) {
        if (r.kind !== 'representation' || !shown(scene, r.id)) continue;
        const theme = (cells.get(r.id)?.transform.params as { colorTheme?: { name: string; params: object } })
          ?.colorTheme;
        if (!theme || Quiet.has(theme.name)) continue;
        const id = `${theme.name}:${hashMurmur32o(theme.params ?? {})}`;
        const at = out.get(id) ?? { theme: theme.name, params: theme.params ?? {}, structures: [] };
        if (!at.structures.includes(root.id)) at.structures.push(root.id);
        if (ByElement.has(theme.name)) {
          // what is drawn: the representation's component, else its structure
          const data = (cells.get(c.id)?.obj?.data ?? cells.get(root.id)?.obj?.data) as Structure | undefined;
          at.elements ??= new Set();
          if (data?.units) for (const e of elementsOf(data)) at.elements.add(e);
        }
        out.set(id, at);
      }
    }
  }
  const list: ThemeLegend[] = [];
  const catalog = ctx.models.themes.catalog.value;
  for (const [id, t] of out) {
    const info = catalog.find((i) => i.name === t.theme);
    const full = info?.legend({ structures: t.structures }, t.params);
    const legend = full && t.elements && full.kind === 'categorical' ? drawnElements(full, t.elements) : full;
    if (!info || !legend || legend.items.length === 0) continue;
    list.push({ id, theme: t.theme, label: info.label, structures: t.structures, legend });
  }
  return list;
}

/** `legendsNow`, again after each change of the engine's data. */
export function themeLegends(ctx: StructFeatureContext): ReadonlyState<readonly ThemeLegend[]> {
  return derive(ctx.engineData, () => legendsNow(ctx));
}
