/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The look's catalog (plugin › Themes › Catalog): every representation type, color theme and size theme a form may
// offer, registered or not, so a picker lists the catalog, never only what has loaded (ui › Views, late parts read
// now). The unloaded ones are listed by name, label and category; picking one registers it (`ensureLookNames`) before
// the update. Labels and categories are the providers' own, kept here so listing loads nothing; each unloaded entry is
// offered only where it applies, by a cheap check of the data that mirrors its provider's `isApplicable` (the
// "none-structure ones absent" rule: plugin › Themes). `names.test.ts` holds the labels, and the checks on the
// fixtures, to the providers'.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ColorThemeCategory as C } from '@molstar/graphics/theme/color/categories';
import { AtomPartialCharge } from '@molstar/model/formats/structure/property/partial-charge';
import { AtomSiteAnisotrop } from '@molstar/model/formats/structure/property/anisotropic';
import { Model } from '@molstar/model/model/structure/model';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import type { PluginContext } from '@molstar/engine/context';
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

type Applies = (structure: Structure) => boolean;
const anyElement: Applies = (s) => s.elementCount > 0;
const polymer: Applies = (s) => s.polymerResidueCount > 0;
const carbohydrate: Applies = (s) => s.models.some((m) => Model.hasCarbohydrate(m));
const bFactors: Applies = (s) =>
  s.models.some((m) => m.atomicConformation.B_iso_or_equiv.isDefined || m.coarseHierarchy.isDefined);

/**
 * Where an unloaded representation type applies: its provider's `isApplicable`, by the same cheap reads of the data
 * (none listed: any structure with elements).
 */
export const RepresentationApplies: Readonly<Record<string, Applies>> = {
  backbone: polymer,
  putty: polymer,
  carbohydrate,
  ellipsoid: (s) => s.elementCount > 0 && s.models.some((m) => AtomSiteAnisotrop.Provider.isApplicable(m)),
};

/** Where an unloaded color or size theme applies: its provider's `isApplicable` (none listed: any structure). */
export const ThemeApplies: Readonly<Record<string, Applies>> = {
  'carbohydrate-symbol': carbohydrate,
  'formal-charge': (s) => s.models.some((m) => m.atomicHierarchy.atoms.pdbx_formal_charge.isDefined),
  'model-index': anyElement,
  occupancy: (s) => s.models.some((m) => m.atomicConformation.occupancy.isDefined),
  'partial-charge': (s) => s.models.some((m) => AtomPartialCharge.Provider.get(m) !== undefined),
  'structure-index': anyElement,
  'trajectory-index': (s) => s.elementCount > 0 && s.models.some((m) => Model.TrajectoryInfo.get(m).size > 1),
  uncertainty: bFactors,
};
export const SizeThemeApplies: Readonly<Record<string, Applies>> = { uncertainty: bFactors };

/**
 * The catalog's choices of a kind that are not registered now and apply to `structure` (none: every one), in the
 * catalog's order. A lazy extension's theme applies by its stub's `applies`, else is offered and a pick that turns out
 * not to apply is refused in words (`representation.update`).
 */
export function unloadedChoices(
  engine: PluginContext,
  registry: LookRegistry,
  kind: 'type' | 'colorTheme' | 'sizeTheme',
  structure?: Structure,
): CatalogChoice[] {
  const s = engine.representation.structure;
  const ok = (check: Applies | undefined) => !structure || (check ?? (() => true))(structure);
  if (kind === 'type') {
    return Object.entries(LazyRepresentations)
      .filter(([name]) => !s.registry.has(name) && ok(RepresentationApplies[name] ?? anyElement))
      .map(([name, r]) => ({ name, label: r.label }));
  }
  if (kind === 'sizeTheme') {
    return Object.entries(StructureSizeThemeNames)
      .filter(([name]) => !s.themes.sizeThemeRegistry.has(name) && ok(SizeThemeApplies[name]))
      .map(([name, t]) => ({ name, label: t.label }));
  }
  const seen = new Set<string>();
  const out: CatalogChoice[] = [];
  const all: (readonly [string, { label: string; category: string; applies?: Applies }])[] = [
    ...Object.entries(LazyThemes),
    ...Object.entries(EngineColorThemeNames),
    ...registry.extensionThemes.map((t) => [t.name, t] as const),
  ];
  for (const [name, t] of all) {
    if (seen.has(name) || s.themes.colorThemeRegistry.has(name)) continue;
    if (!ok(t.applies ?? ThemeApplies[name])) continue;
    seen.add(name);
    out.push({ name, label: t.label, category: t.category });
  }
  return out;
}

/** Whether `name` is one of the catalog's own choices of a param (`type`, `colorTheme`, `sizeTheme`). */
export function inCatalog(param: string, name: string): boolean {
  if (param === 'type') return Object.hasOwn(LazyRepresentations, name);
  if (param === 'colorTheme') return Object.hasOwn(LazyThemes, name) || Object.hasOwn(EngineColorThemeNames, name);
  return param === 'sizeTheme' && Object.hasOwn(StructureSizeThemeNames, name);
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
  /** The data the representation draws: an unloaded choice is offered only where it applies. */
  structure?: Structure,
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
    for (const c of unloadedChoices(engine, registry, kind, structure)) {
      if (listed.has(c.name)) continue;
      listed.add(c.name);
      stubs.add(c.name);
      options.push(c.category === undefined ? [c.name, c.label] : [c.name, c.label, c.category]);
    }
    // the current one, registered though not applicable to the data now: listed as it is
    const current = (params[kind] as { name?: string } | undefined)?.name;
    const reg =
      kind === 'type' ? s.registry : kind === 'colorTheme' ? s.themes.colorThemeRegistry : s.themes.sizeThemeRegistry;
    if (current && !listed.has(current) && reg.has(current)) {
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
