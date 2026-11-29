/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A theme's legend over what is drawn (plugin › Themes › Legends): a table by element lists the elements of the drawn
// data, a table by chain its chains; the other themes keep their table. The one source of a legend's entries: the
// canvas corner and every theme help read it through `ThemeInfo.legend`. Its entries in the theme's own words: a color
// map's param labels as every form shows them (ui's `nameToLabel`: "Alpha helix", "3-10 helix", not `alphaHelix`), a
// key that is a name in words ("Uniform"), an entity's key as the entity ("Entity 1"), never a raw name.

import { Model } from '@molstar/model/model/structure/model/model';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { nameToLabel } from '@molstar/ui/forms/labels';
import type { Legend, LegendCut } from './themes.js';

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

const Chains = new WeakMap<Structure, Map<string, ReadonlySet<string>>>();

/**
 * The chains of a structure's elements as the chain theme keys them (`auth` or `label` asym ids; `<id>|<model>` when the
 * root has several models), once per structure and kind.
 */
export function chainsOf(structure: Structure, kind: 'auth' | 'label'): ReadonlySet<string> {
  let byKind = Chains.get(structure);
  if (!byKind) Chains.set(structure, (byKind = new Map()));
  const cached = byKind.get(kind);
  if (cached) return cached;
  const found = new Set<string>();
  const models = structure.root.models.length > 1;
  for (const unit of structure.units) {
    const model = unit.model;
    const key = (id: string) => (models ? `${id}|${(Model.Index.get(model).value || 0) + 1}` : id);
    const { elements } = unit;
    if (Unit.isAtomic(unit)) {
      const ids =
        kind === 'auth' ? model.atomicHierarchy.chains.auth_asym_id : model.atomicHierarchy.chains.label_asym_id;
      const chainOf = model.atomicHierarchy.chainAtomSegments.index;
      let last = -1;
      for (let i = 0, n = elements.length; i < n; i++) {
        const c = chainOf[elements[i]];
        if (c === last) continue;
        last = c;
        found.add(key(ids.value(c)));
      }
    } else {
      const asym = unit.coarseElements.asym_id;
      for (let i = 0, n = elements.length; i < n; i++) found.add(key(asym.value(elements[i])));
    }
  }
  byKind.set(kind, found);
  return found;
}

/** The entries present in the drawn data, per theme: what its table is cut to. */
const Present: Record<string, (s: Structure, params: Record<string, unknown>) => ReadonlySet<string>> = {
  'element-symbol': (s) => elementsOf(s),
  'chain-id': (s, params) => chainsOf(s, params.asymId === 'label' ? 'label' : 'auth'),
};

/** Whether a theme's table is cut to what is drawn. */
export const cutsToDrawn = (theme: string) => theme in Present;

/**
 * A theme's table cut to the entries the drawn data has: an entry naming several (a palette wrapped: `A, B`) keeps those
 * drawn; by element, the common elements first. A gradient, or a theme with no cut, as it is.
 */
export function drawnLegend(
  theme: string,
  legend: Legend,
  params: Record<string, unknown>,
  drawn: readonly Structure[],
): Legend {
  const present = Present[theme];
  if (!present || legend.kind !== 'categorical') return legend;
  const has = new Set<string>();
  for (const s of drawn) for (const k of present(s, params)) has.add(k);
  const items: { label: string; color: number }[] = [];
  for (const it of legend.items) {
    const parts = it.label.split(', ').filter((p) => has.has(theme === 'element-symbol' ? p.toUpperCase() : p));
    if (parts.length) items.push({ label: parts.join(', '), color: it.color });
  }
  if (theme === 'element-symbol') {
    const rank = (label: string) => {
      const at = Common.indexOf(label.toUpperCase());
      return at < 0 ? Common.length : at;
    };
    // stable: the rest keep the table's order
    items.sort((a, b) => rank(a.label) - rank(b.label));
  }
  return { ...legend, items };
}

/**
 * The theme's words for its table's keys: a color map's params (`colors.custom` of secondary structure, molecule type),
 * each its label or its key in words as the params form shows it (`nameToLabel`). Keys in capitals (elements, residues) stay.
 */
export function themeLabels(params: PD.Params): ReadonlyMap<string, string> {
  const out = new Map<string, string>();
  const walk = (ps: PD.Params, depth: number) => {
    if (depth > 3) return;
    for (const [k, p] of Object.entries(ps)) {
      if (p.type === 'color') {
        // keyed by the param's name across every group the theme has: two color maps with one key (a lower case one,
        // `water` in two maps) take the first one's label; their tables' keys are the same word, so the label is too
        if (/[a-z]/.test(k) && !out.has(k)) out.set(k, p.label || nameToLabel(k));
      } else if (p.type === 'group') walk(p.params, depth + 1);
      else if (p.type === 'mapped') {
        for (const [name] of p.select.options) {
          const inner = p.map(name as string);
          if (inner.type === 'group') walk(inner.params, depth + 1);
        }
      }
    }
  };
  walk(params, 0);
  return out;
}

/** A key that is a name in camelCase (`alphaHelix`): a lower case word, then capitalized ones. */
const NameKey = /^[a-z]+(?:[A-Z][a-z0-9]*)+$/;
/** An entity's key in the entity themes' tables (`<label_entity_id>|<source serial>`; -1: a model of no known source). */
const EntityKey = /^([^|]+)\|(-?\d+)$/;
/** The themes keyed by entity: a chain's table keys `<asym>|<model>` alike, so the form alone does not say. */
const EntityThemes = new Set(['entity-id', 'illustrative']);

/** One key in words (`entryWords`). */
function keyWords(key: string, labels: ReadonlyMap<string, string> | undefined, theme: string | undefined): string {
  const label = labels?.get(key);
  if (label) return label;
  if (NameKey.test(key) || key === theme) return nameToLabel(key);
  const entity = theme !== undefined && EntityThemes.has(theme) ? EntityKey.exec(key) : null;
  if (entity) return `Entity ${entity[1]}${Number(entity[2]) > 0 ? ` (${Number(entity[2]) + 1})` : ''}`;
  return key;
}

/**
 * A categorical entry in words (plugin › Themes › Legends), each key of an entry naming several (a palette wrapped:
 * `1|0, 5|0`) on its own: the theme's label for its key (`themeLabels`), else a name key in words (`nameToLabel`: a
 * camelCase key, or the theme's own name as its one entry, uniform's), else, in the entity themes only, an entity key
 * as its entity ("Entity 1", the source's serial after it when not the first: "Entity 1 (2)"); anything else as the
 * theme wrote it (elements, residues, chains, an extension's own words). Why not every lower case word: a chain's id
 * may be one (`a`); why the entity themes only: a chain's key of a multi-model structure has the entity's form.
 */
export function entryWords(entry: string, labels?: ReadonlyMap<string, string>, theme?: string): string {
  return entry
    .split(', ')
    .map((k) => keyWords(k, labels, theme))
    .join(', ');
}

/**
 * The look menu's legend cut (`StructThemesModel.setLegendCut`): cut to what is drawn (by the table's keys), then in
 * the theme's words.
 */
export const legendCut: LegendCut = (name, legend, props, params, drawn) => {
  const cut = cutsToDrawn(name) ? drawnLegend(name, legend, props, drawn()) : legend;
  if (cut.kind !== 'categorical') return cut;
  const labels = themeLabels(params);
  return { ...cut, items: cut.items.map((i) => ({ ...i, label: entryWords(i.label, labels, name) })) };
};
