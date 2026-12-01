/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The look's catalog (plugin › Themes › Catalog): every representation type, color theme and size theme a form may
// offer, registered or not, so a picker lists the catalog, never only what has loaded (ui › Views, late parts read
// now). The unloaded ones are listed by name, label and category; picking one registers it (`ensureLookNames`) before
// the update. Labels and categories are the providers' own, kept here so listing loads nothing (`catalog.test.ts`
// checks them against the providers).

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ColorThemeCategory as C } from '@molstar/graphics/theme/color/categories';
import type { PluginContext } from '@molstar/plugin/context';
import { LazyRepresentations, LazyThemes, type LookRegistry } from './lazy.js';

/** A choice of the catalog not registered yet. */
export interface CatalogChoice {
  readonly name: string;
  readonly label: string;
  readonly category?: string;
}

/** The engine's other color themes over a structure (`engine-themes.ts`' loaders), by name: label and category. */
export const EngineColorThemeNames: Readonly<Record<string, { label: string; category: string }>> = {
  'atom-id': { label: 'Atom Id', category: C.Atom },
  'carbohydrate-symbol': { label: 'Carbohydrate Symbol', category: C.Residue },
  cartoon: { label: 'Cartoon', category: C.Misc },
  'element-index': { label: 'Element Index', category: C.Atom },
  'entity-source': { label: 'Entity Source', category: C.Chain },
  'formal-charge': { label: 'Formal Charge', category: C.Atom },
  hydrophobicity: { label: 'Hydrophobicity', category: C.Residue },
  illustrative: { label: 'Illustrative', category: C.Misc },
  'model-index': { label: 'Model Index', category: C.Chain },
  'molecule-type': { label: 'Molecule Type', category: C.Residue },
  occupancy: { label: 'Occupancy', category: C.Atom },
  'operator-hkl': { label: 'Operator HKL', category: C.Symmetry },
  'operator-name': { label: 'Operator Name', category: C.Symmetry },
  'partial-charge': { label: 'Partial Charge', category: C.Atom },
  'polymer-id': { label: 'Polymer Chain Id', category: C.Chain },
  'polymer-index': { label: 'Polymer Chain Instance', category: C.Chain },
  'residue-charge': { label: 'Residue Charge', category: C.Residue },
  'structure-index': { label: 'Structure Index', category: C.Chain },
  'trajectory-index': { label: 'Trajectory Index', category: C.Chain },
  'unit-index': { label: 'Chain Instance', category: C.Chain },
};

/** The size themes over a structure that load on first use (`EngineSizeThemes`' loaders), by name: their label. */
export const StructureSizeThemeNames: Readonly<Record<string, { label: string }>> = {
  uncertainty: { label: 'Uncertainty/Disorder' },
};

/** The catalog's choices of a kind that are not registered now, in the catalog's order. */
export function unloadedChoices(
  engine: PluginContext,
  registry: LookRegistry,
  kind: 'type' | 'colorTheme' | 'sizeTheme',
): CatalogChoice[] {
  const s = engine.representation.structure;
  if (kind === 'type') {
    return Object.entries(LazyRepresentations)
      .filter(([name]) => !s.registry.has(name))
      .map(([name, r]) => ({ name, label: r.label }));
  }
  if (kind === 'sizeTheme') {
    return Object.entries(StructureSizeThemeNames)
      .filter(([name]) => !s.themes.sizeThemeRegistry.has(name))
      .map(([name, t]) => ({ name, label: t.label }));
  }
  const seen = new Set<string>();
  const out: CatalogChoice[] = [];
  const all = [
    ...Object.entries(LazyThemes),
    ...Object.entries(EngineColorThemeNames),
    ...registry.extensionThemes.map((t) => [t.name, t] as const),
  ];
  for (const [name, t] of all) {
    if (seen.has(name) || s.themes.colorThemeRegistry.has(name)) continue;
    seen.add(name);
    out.push({ name, label: t.label, category: t.category });
  }
  return out;
}

/** A structure representation's definition with the catalog's unloaded choices, and which they are, by param. */
export interface CatalogDefinition {
  readonly definition: PD.Params;
  /** Per mapped param (`type`, `colorTheme`, `sizeTheme`): the choices listed but not loaded (a pick loads one). */
  readonly pending: Readonly<Record<string, readonly string[]>>;
}

const Kinds = ['type', 'colorTheme', 'sizeTheme'] as const;

/**
 * A structure representation's definition (the engine's: what is registered and applies now) with every choice of
 * the catalog listed: the unloaded ones appended by label and category (their case an empty group until loaded), and
 * the current value's always there (a theme a preset set that does not apply).
 */
export function catalogDefinition(
  engine: PluginContext,
  registry: LookRegistry,
  definition: PD.Params,
  params: Readonly<Record<string, unknown>>,
): CatalogDefinition {
  const out: PD.Params = { ...definition };
  const pending: Record<string, string[]> = {};
  const s = engine.representation.structure;
  for (const kind of Kinds) {
    const def = definition[kind] as PD.Mapped<PD.NamedParams> | undefined;
    if (def?.type !== 'mapped') continue;
    const options = [...def.select.options] as [string, string, string?][];
    const listed = new Set(options.map(([v]) => v));
    const stubs = new Set<string>();
    for (const c of unloadedChoices(engine, registry, kind)) {
      if (listed.has(c.name)) continue;
      listed.add(c.name);
      stubs.add(c.name);
      options.push(c.category === undefined ? [c.name, c.label] : [c.name, c.label, c.category]);
    }
    // the current one, registered though not applicable to the data now: listed as it is
    const current = (params[kind] as { name?: string } | undefined)?.name;
    const reg = kind === 'type' ? s.registry : kind === 'colorTheme' ? s.themes.colorThemeRegistry : undefined;
    if (current && !listed.has(current) && reg?.has(current)) {
      const p = reg.get(current) as { label: string; category?: string };
      options.push(p.category ? [current, p.label, p.category] : [current, p.label]);
      listed.add(current);
    }
    if (options.length === def.select.options.length) continue;
    const base = def.map;
    const empty = PD.Group({});
    // the engine's case for a registered name (applicable or not), an empty group for one not loaded yet
    const map = (name: string): PD.Any => (stubs.has(name) ? empty : base(name));
    out[kind] = { ...def, select: { ...def.select, options: options as [string, string][] }, map };
    if (stubs.size) pending[kind] = [...stubs];
  }
  return { definition: out, pending };
}
