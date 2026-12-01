/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A preset is data out (plugin › Presets): a pure `build` from a structure's facts and its params to `repr` nodes
// (components written as queries, with their representations), applied by `structure.apply-preset` as one undo step.
// The built-in catalog's ported presets live here, with the automatic choice (plugin › Presets › Auto); the engine's
// other presets are wrapped (`wrapped.ts`).

import type { Node, Params, Value } from '@molstar/core/repr/tree';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { StructResult } from '../../commands/types.js';
import type { StructIssue } from '../../reporting/log.js';
import type { Target } from '../component/target.js';

/** A structure's size class, by the configured thresholds (`config.presets.auto.sizeThresholds`). */
export type StructureSize = 'small' | 'medium' | 'large' | 'huge' | 'gigantic';

/** The longest entity sequence of each polymer kind, in residues (0: none). */
export interface PolymerLengths {
  readonly protein: number;
  /** DNA and RNA. */
  readonly nucleic: number;
}

/** What a pure `build` reads: a structure's facts, computed once per structure version and cached. */
export interface StructureFacts {
  readonly atoms: number;
  readonly residues: number;
  readonly polymerResidues: number;
  readonly polymerGaps: number;
  /** The entity types present ('polymer', 'non-polymer', 'branched', 'water', …). */
  readonly entityKinds: readonly string[];
  readonly hasCarbohydrates: boolean;
  /** A per-residue confidence score (a predicted model's). */
  readonly hasConfidence: boolean;
  /** One model of a PDB entry (its id a PDB id: `1abc`, `pdb_00001abc`): what a PDB service annotates. */
  readonly pdbEntry: boolean;
  /**
   * The first model's experiment, by the file's methods (the engine's `Model.isFromXray`, `isFromNmr`,
   * `probablyHasDensityMap`): what a validation report holds for it (v5's presets' `isApplicable`).
   */
  readonly experiment: { readonly xray: boolean; readonly nmr: boolean; readonly densityMap: boolean };
  /**
   * The first model's source format, the engine's `sourceData.kind` (`mmCIF`, `pdb`, `CCD`, `sdf`, …): a chemical
   * component dictionary entry is `CCD` (v5's `CCDFormat.is`).
   */
  readonly sourceFormat: string;
  /** Units with polymer residues (a chain per operator): one has no symmetry, an interface needs two. */
  readonly polymerUnits: number;
  /**
   * The longest entity sequence of each polymer kind, in residues (0: none of that kind), by the models' sequences: a
   * membrane is placed around protein chains of 15 residues or more, NtC steps annotate nucleic acids.
   */
  readonly polymerLengths: PolymerLengths;
  /**
   * The first model's mmCIF categories (none for another format): an annotation the file carries (NtC steps, partial
   * charges) that an extension's preset reads, as v5's `isApplicable` did.
   */
  readonly categories: readonly string[];
  readonly spaceGroup?: string;
  readonly models: number;
  /** Many entities in many copies: a mesoscale model. */
  readonly mesoscale: boolean;
  /** Coarse-grained units only. */
  readonly coarse: boolean;
  readonly size: StructureSize;
}

/** What a preset's `build` returns: the nodes (the truth), what the view does after, what it says. */
export interface PresetResult {
  readonly nodes: readonly Node[];
  readonly view?: { readonly focus?: Target; readonly camera?: 'reset' | 'keep' };
  readonly issues?: readonly StructIssue[];
}

export interface StructPreset<P extends PD.Params = PD.Params> {
  /**
   * 'atomic-detail', 'ext:anvil-membrane': letters, digits, `:`, `_` and `-` (the command menu's Preset rows are
   * `structure.apply-preset.<id>`, its key no dots).
   */
  readonly id: string;
  /** Its earlier ids: `presets.get` resolves them (a saved session's applied preset, a load naming one); never listed. */
  readonly aliases?: readonly string[];
  readonly kind: 'hierarchy' | 'representation';
  readonly title: string;
  readonly description?: string;
  /** The menu's grouping (Basic, Surfaces, …). */
  readonly group?: string;
  /** Its glyph in the command menu's Preset rows: a name of the icon registry (monochrome, as every command's). */
  readonly icon?: string;
  readonly thumbnail?: string;
  /** Adds beside what is there, never replaces. */
  readonly adds?: boolean;
  /** A provider in the editor registry (`preset:<id>`). */
  params(facts: StructureFacts): P;
  /** False or a reason: listed greyed with it, and refused. */
  applies?(facts: StructureFacts): boolean | string;
  /**
   * False or a reason: the menu lists it greyed with it, but it still applies when asked (a load, a host's run): for a
   * preset whose `after` judges each structure itself (an annotation's service, which keeps the look where it has
   * nothing). Why apart from `applies`: a load of several structures, one not covered, must not fail.
   */
  offered?(facts: StructureFacts): boolean | string;
  /** Pure: no engine, no effects. A wrapped preset has none. */
  build?(facts: StructureFacts, values: PD.Values<P>): PresetResult;
  /** The rule of a preset that applies another (`auto`): the chosen preset's id and params. */
  choose?(facts: StructureFacts, values: PD.Values<P>): { readonly id: string; readonly params?: object };
  /**
   * An extension's hierarchy preset (`kind: 'hierarchy'`, plugin › Loading › Hierarchy): the command a load naming it
   * runs, in the load's group, with `{ trajectory, params?, visuals }`, answering `{ structures }`; their look its own.
   */
  readonly command?: string;
  /** An engine preset applied for real: no preview, no dry run (`wrapped.ts`). */
  readonly wrapped?: boolean;
  /**
   * What it does after its nodes are written, in the apply's one step (plugin › Presets › Apply): commands run by id
   * through `run` (a lazy extension's: the first run loads it), their results read to decide the next, for each
   * structure it is applied to. A run that fails fails the apply (a group is all or nothing): nothing is changed. Not in
   * a dry run or a preview (they show the nodes).
   */
  after?(structure: string, values: PD.Values<P>, run: PresetRun): Promise<void>;
}

/** How a preset's `after` runs a command (in the apply's group): its result, a failure already failing the apply. */
export type PresetRun = (command: string, args: object) => Promise<StructResult>;

/** The common params: hydrogens, quality, the theme (global, carbon and symmetry colors, focus). */
export const CommonPresetParams = {
  ignoreHydrogens: PD.Boolean(false),
  quality: PD.Select('auto', PD.arrayToOptions(['auto', 'medium', 'high', 'highest', 'low', 'lowest'] as const)),
  theme: PD.Group({
    /** A color theme for every representation; empty: each representation's own default. */
    global: PD.Text(''),
    carbon: PD.Select('chain-id', PD.arrayToOptions(['chain-id', 'operator-name', 'element-symbol'] as const)),
    symmetry: PD.Text(''),
    focus: PD.Text(''),
  }),
};
export type CommonPresetValues = PD.Values<typeof CommonPresetParams>;

const plain = (record: Readonly<Record<string, unknown>>): Params => {
  const out: Record<string, Value> = {};
  for (const [k, v] of Object.entries(record)) if (v !== undefined) out[k] = v as Value;
  return out;
};

/** A component node of a preset's result: its target written as a query (a keyword or an expression's text). */
export function component(query: string, label: string, representations: readonly Node[]): Node {
  return { kind: 'component', params: { query, label }, children: representations };
}

/** A representation node: a type, its color theme (`color`, `colorParams`) and its type's params (`typeParams`). */
export function repr(type: string, params: { color?: string; colorParams?: object; typeParams?: object } = {}): Node {
  return {
    kind: 'representation',
    params: plain({
      type,
      color: params.color || undefined,
      colorParams: params.colorParams && plain(params.colorParams as Record<string, unknown>),
      typeParams: params.typeParams && plain(params.typeParams as Record<string, unknown>),
    }),
  };
}

/** The representation params the common values give (only what differs from the representation's own defaults). */
function common(values: CommonPresetValues, more: object = {}) {
  return {
    ...(values.quality !== 'auto' ? { quality: values.quality } : {}),
    ...(values.ignoreHydrogens ? { ignoreHydrogens: true } : {}),
    ...more,
  };
}

const carbon = (values: CommonPresetValues) => ({ carbonColor: { name: values.theme.carbon, params: {} } });

/** The global theme, or none (each representation's default). */
const theme = (values: CommonPresetValues) => values.theme.global || undefined;

/** The common values as a pure preset's representation reads them (an extension's preset with v5's common params). */
export const CommonPresetParts = { typeParams: common, theme, carbon } as const;

export const EmptyPreset: StructPreset<typeof CommonPresetParams> = {
  id: 'empty',
  kind: 'representation',
  title: 'Empty',
  group: 'Basic',
  icon: 'square',
  description: 'Nothing shown: the structure without components.',
  params: () => CommonPresetParams,
  build: () => ({ nodes: [] }),
};

export const PolymerCartoonPreset: StructPreset<typeof CommonPresetParams> = {
  id: 'polymer-cartoon',
  kind: 'representation',
  title: 'Polymer cartoon',
  group: 'Basic',
  icon: 'cartoon',
  description: 'Polymers as cartoon.',
  params: () => CommonPresetParams,
  build: (_, v) => ({
    nodes: [
      component('polymer', 'Polymer', [
        repr('cartoon', { color: v.theme.symmetry || theme(v), typeParams: common(v) }),
      ]),
    ],
  }),
};

export const PolymerAndLigandPreset: StructPreset<typeof CommonPresetParams> = {
  id: 'polymer-and-ligand',
  kind: 'representation',
  title: 'Polymer and ligand',
  group: 'Basic',
  icon: 'ligand',
  description: 'Polymers as cartoon, ligands as ball and stick, carbohydrates as symbols, water faded.',
  params: () => CommonPresetParams,
  build: (facts, v) => {
    const t = common(v);
    const atoms = (alpha?: number) =>
      repr('ball-and-stick', {
        color: theme(v),
        colorParams: carbon(v),
        typeParams: common(v, alpha ? { alpha } : {}),
      });
    const nodes = [
      component('polymer', 'Polymer', [repr('cartoon', { color: v.theme.symmetry || theme(v), typeParams: t })]),
      component('ligand', 'Ligand', [atoms()]),
      component('non-standard', 'Non-standard', [atoms()]),
      ...(facts.hasCarbohydrates
        ? [
            component('branched', 'Carbohydrate', [
              atoms(0.3),
              repr('carbohydrate', { color: theme(v), typeParams: t }),
            ]),
          ]
        : []),
      component('water', 'Water', [atoms(0.6)]),
      component('ion', 'Ion', [atoms()]),
      component('lipid', 'Lipid', [atoms(0.6)]),
      ...(facts.coarse
        ? [component('coarse', 'Coarse', [repr('spacefill', { color: theme(v) ?? 'chain-id', typeParams: t })])]
        : []),
    ];
    return { nodes };
  },
};

/** Past these many atoms atomic detail draws lines (the engine's numbers, kept as constants of the ported preset). */
const AtomicDetailLines = 100_000;

export const AtomicDetailPreset: StructPreset<typeof CommonPresetParams & { showCarbohydrateSymbol: PD.BooleanParam }> =
  {
    id: 'atomic-detail',
    kind: 'representation',
    title: 'Atomic detail',
    group: 'Basic',
    icon: 'ball-and-stick',
    description: 'Everything in atomic detail.',
    params: () => ({ ...CommonPresetParams, showCarbohydrateSymbol: PD.Boolean(false) }),
    build: (facts, v) => {
      const type = facts.coarse ? 'spacefill' : facts.atoms > AtomicDetailLines ? 'line' : 'ball-and-stick';
      const symbols = v.showCarbohydrateSymbol && facts.hasCarbohydrates && facts.atoms <= AtomicDetailLines;
      return {
        nodes: [
          component('all', 'All', [repr(type, { color: theme(v), colorParams: carbon(v), typeParams: common(v) })]),
          ...(symbols
            ? [
                component('branched', 'Carbohydrate', [
                  repr('carbohydrate', { color: theme(v), typeParams: common(v, { alpha: 0.4 }) }),
                ]),
              ]
            : []),
        ],
      };
    },
  };

/** The automatic choice's numbers (plugin › Presets › Auto): `config.presets.auto`. */
export interface AutoRule {
  readonly gapRatio: number;
  readonly qualityTheme: string | undefined;
}

/**
 * `auto`: a rule over facts (plugin › Presets › Auto): small, atomic detail with carbohydrate symbols; medium, atomic
 * detail, or polymer and ligand when residues per polymer gap exceed the ratio (no gaps: always); large, polymer
 * cartoon; huge and gigantic, coarse surface, or level of detail for a mesoscale model. A model with a confidence score is colored by it.
 */
export function autoPreset(rule: () => AutoRule): StructPreset<typeof CommonPresetParams> {
  return {
    id: 'auto',
    kind: 'representation',
    title: 'Automatic',
    group: 'Basic',
    icon: 'sparkles',
    description: 'By the size of the structure: smaller ones in more detail, larger ones as surfaces.',
    params: () => CommonPresetParams,
    choose(facts, values) {
      const { gapRatio, qualityTheme } = rule();
      const params =
        facts.hasConfidence && qualityTheme && !values.theme.global
          ? { ...values, theme: { ...values.theme, global: qualityTheme } }
          : values;
      switch (facts.size) {
        case 'huge':
        case 'gigantic':
          return { id: facts.mesoscale ? 'auto-lod' : 'coarse-surface', params };
        case 'large':
          return { id: 'polymer-cartoon', params };
        case 'medium':
          // the engine's rule (presets/auto.ts): residues per gap above the ratio (infinite with no gap); else it falls
          // through to the small branch, carbohydrate symbols included
          if (facts.polymerResidues / facts.polymerGaps > gapRatio) {
            return { id: 'polymer-and-ligand', params };
          }
          return { id: 'atomic-detail', params: { ...params, showCarbohydrateSymbol: true } };
        default:
          return { id: 'atomic-detail', params: { ...params, showCarbohydrateSymbol: true } };
      }
    },
  };
}

/** The ported catalog, pure (the automatic choice is composed by the feature with its configured rule). */
export const PurePresets: readonly StructPreset[] = [
  EmptyPreset,
  AtomicDetailPreset as unknown as StructPreset,
  PolymerCartoonPreset,
  PolymerAndLigandPreset,
];

/** A preset's params at their defaults, with `values` over them (a nested group merged, not replaced). */
export function presetValues(preset: StructPreset, facts: StructureFacts, values?: object): PD.Values<PD.Params> {
  const params = preset.params(facts);
  const defaults = PD.getDefaultValues(params) as Record<string, unknown>;
  if (!values) return defaults;
  const out: Record<string, unknown> = { ...defaults };
  for (const [k, v] of Object.entries(values)) {
    const d = defaults[k];
    out[k] =
      v && typeof v === 'object' && !Array.isArray(v) && d && typeof d === 'object' && !Array.isArray(d)
        ? { ...(d as object), ...(v as object) }
        : v;
  }
  return out;
}
