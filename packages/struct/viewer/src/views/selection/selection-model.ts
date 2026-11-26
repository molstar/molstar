/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Selection panel's state, with no DOM (viewer › Selection): the summary, its row (Select all, Invert, Expand,
// Around) and its menu (history, named selections, Save as), the empty hint by mode, and the action sections in order,
// each with its form, its one Apply (its command on the selection) and why it is greyed. Every action is a command run
// as the person's; the view only draws this.

import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { ContextMenuItem } from '@molstar/ui/components/context-menu/context-menu';
import type { LayerItem, LayerListModel } from '@molstar/ui/components/layer-row/layer-list-model';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import {
  type Granularity,
  type Ref,
  sceneDisplayLabels,
  type StructPlugin,
  type StructResult,
} from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';
import { StructLayerList } from '../looks/layer-list.js';
import { ClippingSectionModel, latestWins } from './clipping-model.js';

/** The action sections, in their order (viewer › Selection). */
export type SelectionSectionId = 'color' | 'show-as' | 'component' | 'measure' | 'clipping' | 'superpose' | 'focus';

export const SectionTitles: Readonly<Record<SelectionSectionId, string>> = {
  color: 'Color, transparency, glow',
  'show-as': 'Show as',
  component: 'Make a component',
  measure: 'Measure and label',
  clipping: 'Clipping',
  superpose: 'Superpose',
  focus: 'Focus',
};

/** The viewer spec's selection items (`viewerSpec.selection`, viewer › Selection). */
export interface SelectionPanelOptions {
  readonly summary?: {
    /** The summary names this many structures, counts the rest (3). */
    readonly namedStructures?: number;
  };
  /** One action section open at a time (on); off: each opens and folds on its own. */
  readonly oneOpen?: boolean;
  /** Superpose's reference until one is picked: the first of the selection's structures, or the one with most atoms. */
  readonly superposeReference?: 'first' | 'most-atoms';
}

/** Superpose lists this many structures, then "Show all (N)" (EC-368). */
export const SuperposeListed = 5;

/** A structure's row in Superpose (EC-93): its part (the reference, moved onto it, or out) and why. */
export interface SuperposeRow {
  readonly ref: Ref;
  readonly label: string;
  readonly role: 'reference' | 'moves' | 'out';
  /** Its contribution ("8 residues", "its SIFTS mapping") or why it gives none ("nothing selected in it"). */
  readonly why: string;
}

export interface SelectionHost {
  readonly plugin: StructPlugin;
  /** A command as the person's (`viewer.run`): its result goes to the status line; a gesture's runs are one step. */
  run(id: string, args?: object, options?: { gesture?: string }): Promise<StructResult>;
}

/** The summary block: what is selected in Mol* words, a line per structure. */
export interface SelectionSummaryView {
  readonly empty: boolean;
  /** "8 residues", "1 atom". */
  readonly label: string;
  /** "1CBS · 8 residues", one per named structure. */
  readonly lines: readonly string[];
  /** Structures past the named ones: "and N more structures" (EC-72). */
  readonly more: number;
}

/** The style layer kinds the Color section applies (`representation.add-layer`; Color is `representation.color`). */
export type LayerKind = 'color' | 'transparency' | 'emissive' | 'substance';
export const LayerKinds: readonly (readonly [LayerKind, string])[] = [
  ['color', 'Color'],
  ['transparency', 'Transparency'],
  ['emissive', 'Glow'],
  ['substance', 'Material'],
];

/** The measure kinds and the atoms each needs (plugin › Measurements). */
export const MeasureKinds = [
  ['distance', 'Distance', 2],
  ['angle', 'Angle', 3],
  ['dihedral', 'Dihedral', 4],
  ['label', 'Label', 1],
  ['orientation', 'Orientation', 1],
  ['plane', 'Plane', 1],
] as const;
export type MeasureKind = (typeof MeasureKinds)[number][0];
const byAtoms = (k: MeasureKind) => k === 'distance' || k === 'angle' || k === 'dihedral';
/** How many atoms a pick holds (one: an atom's pick; more: a part, a residue or a chain). */
const lociSize = (loci: {
  readonly elements: readonly { readonly indices: Parameters<typeof OrderedSet.size>[0] }[];
}) => loci.elements.reduce((n, e) => n + OrderedSet.size(e.indices), 0);

/** The superposition methods (plugin › Tools › Superposition), each its command. */
export const SuperposeMethods = [
  ['by-chains', 'Chains (sequence alignment)'],
  ['by-tm-align', 'Chains (TM-align)'],
  ['by-atoms', 'Atoms'],
  ['by-ligands', 'Ligands'],
  ['by-database', 'Database (SIFTS)'],
] as const;
export type SuperposeMethod = (typeof SuperposeMethods)[number][0];

/** The common representation types (the type strip's, Scene's), each with its word. */
export const ShowTypes = [
  ['cartoon', 'Cartoon'],
  ['ball-and-stick', 'Ball & Stick'],
  ['spacefill', 'Spacefill'],
  ['molecular-surface', 'Molecular surface'],
  ['gaussian-surface', 'Gaussian surface'],
] as const;

/** The Color section's swatches: data colors (`0xRRGGBB`), the last a color the person sets. */
export const LayerColors: readonly (readonly [number, string])[] = [
  [0xe15759, 'Red'],
  [0xf28e2b, 'Orange'],
  [0xedc948, 'Yellow'],
  [0x59a14f, 'Green'],
  [0x4e79a7, 'Blue'],
  [0xb07aa1, 'Purple'],
  [0x9c755f, 'Brown'],
  [0xbab0ac, 'Grey'],
];

const MaterialParams = {
  metalness: PD.Numeric(0, { min: 0, max: 1, step: 0.01 }),
  roughness: PD.Numeric(1, { min: 0, max: 1, step: 0.01 }),
  bumpiness: PD.Numeric(0, { min: 0, max: 1, step: 0.01 }),
};
const AmountParams = { value: PD.Numeric(0.5, { min: 0, max: 1, step: 0.01 }) };
/** Which representations a layer is on (v5's "representations"): none picked is every one; every registered type. */
const layerOnParams = (types: readonly (readonly [string, string])[]) => ({
  representations: PD.MultiSelect<string>(
    [],
    types.map(([v, l]) => [v, l] as [string, string]),
    {
      emptyValue: 'All',
    } as never,
  ),
});
/** The measurements' options (`measurement.set-options`, v5's Measurements › Options). */
const MeasureOptionParams = {
  distanceUnitLabel: PD.Text('\u212B', { label: 'Distance unit' }),
  textColor: PD.Color(0x000000 as never, { label: 'Text color' }),
};

/** Superposition results as `superposition.list` answers. */
export interface Superposed {
  readonly structure: Ref;
  readonly rmsd: number;
}

const Empty = 'Select something first';

export class SelectionPanelModel {
  readonly #host: SelectionHost;
  readonly #off: (() => void)[] = [];
  readonly summary: ReadonlyState<SelectionSummaryView>;
  /** The empty hint by mode, and whether it offers "Select on the canvas" (Interact). */
  readonly hint: ReadonlyState<{ readonly text: string; readonly selectOnCanvas: boolean } | undefined>;
  /** The open sections (one at a time with `oneOpen`, the default). */
  readonly open = new State<readonly SelectionSectionId[]>(['color']);
  readonly #oneOpen: boolean;
  readonly #label: (ref: Ref) => string;
  /** Why each section's Apply is greyed now, or nothing. */
  readonly reason: Readonly<Record<SelectionSectionId, ReadonlyState<string | undefined>>>;
  /** The selection's structures (the summary's, the layers', Superpose's). */
  readonly structures: ReadonlyState<readonly Ref[]>;

  // Color, transparency, glow
  readonly layerKind = new State<LayerKind>('color');
  readonly color = new State<number>(LayerColors[4][0]);
  /** The Custom tile picked (its color the person's, set in the picker). */
  readonly customColor = new State(false);
  readonly amount = new ParamsFormModel(AmountParams);
  readonly material = new ParamsFormModel(MaterialParams);
  /** The representation types the layer is on (none: every one): every registered type once read (`scene.read-node`). */
  readonly layerOn = new State(new ParamsFormModel(layerOnParams(ShowTypes)));
  /** The style layers on the selection's structures (on every current one with nothing selected). */
  readonly layers: ReadonlyState<readonly LayerItem[]>;
  /** The layers as a list to edit in place (`@molstar/ui`'s layer row): every change a command (viewer › Selection). */
  readonly layerList: LayerListModel;

  // Show as; Make a component
  readonly showType = new State<string>('ball-and-stick');
  /** Add the type beside the others, or Replace them (`representation.set`'s `replace`). */
  readonly showMode = new State<'add' | 'replace'>('add');
  readonly componentName = new State('');
  /** The type the component is shown as; `none` adds it with none. */
  readonly componentType = new State<string>('none');

  // Measure and label
  readonly measureKind = new State<MeasureKind>('distance');
  /** The measurements' options: each change one `measurement.set-options` (a commit). */
  readonly measureOptions: ParamsFormModel<typeof MeasureOptionParams>;
  /** The atoms picked for a measurement: the selection's additions, in the order added (F-SEL-12). */
  readonly picked: ReadonlyState<number>;
  /** The picked parts, in order, each with its words (what a measurement takes, F-SEL-12); the last ones are measured. */
  readonly pickedParts: ReadonlyState<
    readonly { readonly index: number; readonly label: string; readonly measured: boolean }[]
  >;
  /** Why the kind picked cannot be added yet ("An angle needs 3, 1 picked"); none when it can. */
  readonly measureWhy: ReadonlyState<string | undefined>;
  /**
   * The measure tool's button, named for what happens next (viewer › Visual language, Words): "Pick 2 atoms or parts"
   * with nothing picked, "Pick 1 more atom" while the kind needs more ("part" once a pick is more than one atom: a
   * residue, a chain), else "Pick atoms or parts to measure".
   */
  readonly measureNext: ReadonlyState<string>;
  /** The measurements made (the scene's), newest last. */
  readonly measurements: ReadonlyState<readonly { ref: Ref; label: string }[]>;

  // Clipping; Superpose
  /** The Clipping section (its own model: viewer › Selection › Clipping). */
  readonly clipping: ClippingSectionModel;
  readonly method = new State<SuperposeMethod>('by-chains');
  /** C-alpha (trace) atoms only (v5's "Trace only"; chains, TM-align, database). */
  readonly traceOnly = new State(true);
  /** The reference structure picked; none: the first of the selection's (`viewerSpec.selection.superposeReference`). */
  readonly reference = new State<Ref | undefined>(undefined);
  readonly superposed = new State<readonly Superposed[]>([]);
  /** Every current structure's row, the reference first (EC-93). */
  readonly superposeRows: ReadonlyState<readonly SuperposeRow[]>;
  /** Past `SuperposeListed` rows, all shown (EC-368). */
  readonly showAllStructures = new State(false);

  /** "Save as…" open with its name. */
  readonly saving = new State<string | undefined>(undefined);

  constructor(host: SelectionHost, options: SelectionPanelOptions = {}) {
    this.#host = host;
    this.clipping = new ClippingSectionModel({
      plugin: host.plugin,
      run: (id, args, options) => host.run(id, args, options),
    });
    const { plugin } = host;
    this.measureOptions = new ParamsFormModel(MeasureOptionParams, undefined, {
      onChange: (next, changed) => void this.#run('measurement.set-options', { values: { [changed]: next[changed] } }),
    });
    const selection = plugin.models.selection;
    const scene = plugin.models.scene;
    const named = options.summary?.namedStructures ?? 3;
    this.#oneOpen = options.oneOpen ?? true;
    const byAtomsFirst = options.superposeReference === 'most-atoms';
    // EC-32: two of one name told apart ("1CBS", "1CBS (2)")
    const labels = derive(scene.roots, (roots) => sceneDisplayLabels(roots));
    const label = (ref: Ref) => labels.value.get(ref) ?? scene.get(ref)?.label ?? ref;
    this.#label = label;
    this.structures = derive(selection.summary, (s) => s.structures);
    this.summary = derive([selection.summary, selection.byStructure], (s, by) => {
      const parts = [...by].filter(([, p]) => p.count.atoms > 0);
      return {
        empty: s.count.atoms === 0,
        label: s.label,
        lines: parts.slice(0, named).map(([ref, p]) => `${label(ref)} · ${words(p.count)}`),
        more: Math.max(0, parts.length - named),
      };
    });
    this.hint = derive([selection.summary, selection.mode], (s, mode) =>
      s.count.atoms > 0
        ? undefined
        : mode === 'interact'
          ? {
              text: 'Clicks on the canvas focus now. Switch to Select to pick atoms and residues, or pick residues in the sequence.',
              selectOnCanvas: true,
            }
          : { text: 'Click atoms or residues, or type a target (⌘K).', selectOnCanvas: false },
    );
    this.picked = derive(selection.additions, (a) => a.length);
    // the last n picks are what the kind picked measures (a geometric kind: its count)
    this.pickedParts = derive([selection.additions, this.measureKind], (_, kind) => {
      const loci = selection.additionLoci();
      const need = byAtoms(kind) ? MeasureKinds.find((k) => k[0] === kind)![2] : 0;
      return loci.map((a, i) => ({
        index: i,
        label: `${label(a.ref)} ${selection.addressOf(a.loci, 4) ?? 'part'}`,
        measured: i >= loci.length - need && loci.length >= need,
      }));
    });
    this.measureWhy = derive([this.picked, this.measureKind], (n, kind) => {
      const need = MeasureKinds.find((k) => k[0] === kind)![2];
      return byAtoms(kind) && n < need
        ? `${kind === 'angle' ? 'An' : 'A'} ${kind} needs ${need}, ${n} picked`
        : undefined;
    });
    this.measureNext = derive([selection.additions, this.measureKind], (additions, kind) => {
      const need = MeasureKinds.find((k) => k[0] === kind)![2];
      const more = need - additions.length;
      if (!byAtoms(kind) || more <= 0) return 'Pick atoms or parts to measure';
      // nothing picked: no "more"; a pick of more than one atom (a residue, a chain) is a part
      if (additions.length === 0) return `Pick ${need} atoms or parts`;
      const atoms = selection.additionLoci().every((a) => lociSize(a.loci) === 1);
      return `Pick ${more} more ${atoms ? 'atom' : 'part'}${more === 1 ? '' : 's'}`;
    });
    const empty = derive(selection.summary, (s) => s.count.atoms === 0);
    this.needsSelection = derive(empty, (e) => (e ? Empty : undefined));
    // every structure loaded (`scene.current` narrows to the selection's while there is one)
    const loaded = derive(scene.roots, (roots) => roots.filter((n) => n.kind === 'structure').map((n) => n.id));
    const has = (id: string) => plugin.commands.get(id) !== undefined;
    const missing = (id: string, what: string) => (has(id) ? undefined : `${what} is not part of this viewer`);
    const ifEmpty = (id: string, what: string) => derive(empty, (e) => missing(id, what) ?? (e ? Empty : undefined));
    const focus = plugin.models.focus;
    this.reason = {
      color: ifEmpty('representation.color', 'Coloring'),
      'show-as': ifEmpty('representation.set', 'Show as'),
      component: derive([empty, this.componentName], (e, n) =>
        e ? Empty : n.trim() ? missing('component.add', 'Making a component') : 'Name the component',
      ),
      measure: derive([empty, this.picked, this.measureKind], (e, n, kind) => {
        const off = missing('measurement.add', 'Measuring');
        if (off) return off;
        const need = MeasureKinds.find((k) => k[0] === kind)![2];
        if (byAtoms(kind) && n < need) return `A ${kind} needs ${need} atoms, ${n} picked`;
        return e ? Empty : undefined;
      }),
      // + Add cuts what the selection is drawn as, or with nothing selected everything drawn
      clipping: derive(
        [empty, this.clipping.types, this.clipping.chosen],
        (e, types, chosen) =>
          missing('clipping.add', 'Clipping') ??
          (!e && types.length > 0 && chosen.length === 0 ? 'Pick a type to cut' : undefined),
      ),
      superpose: derive([this.structures, this.method, loaded], (refs, method, current) => {
        const off = missing(`superposition.${method}`, 'Superposing');
        if (off) return off;
        if (method === 'by-database')
          return current.length < 2 ? `Superposing needs 2 structures, ${current.length} loaded` : undefined;
        return refs.length < 2 ? `Needs 2 structures with a selection, ${refs.length} has one` : undefined;
      }),
      focus: focus ? ifEmpty('focus.set', 'Focus') : derive(empty, () => 'Focus is not part of this viewer'),
    };
    // the layers of the selection's structures, else of every current one (one list model for every view, viewer › Looks)
    const where = derive([this.structures, scene.current], (sel, cur) => (sel.length ? sel : cur));
    const layers = new StructLayerList(plugin, where, label, {
      run: (id, args, gesture) => this.#run(id, args, gesture),
      clear: () => this.clearLayers(),
    });
    this.#off.push(() => layers.dispose());
    this.layers = layers.layers;
    this.layerList = layers.model;
    this.superposeRows = derive(
      [selection.byStructure, loaded, this.method, this.reference],
      (by, current, method, picked) => {
        const database = method === 'by-database';
        const counts = (ref: Ref) => by.get(ref)?.count;
        const taking = current.filter((r) => database || (counts(r)?.atoms ?? 0) > 0);
        const first =
          picked && taking.includes(picked)
            ? picked
            : byAtomsFirst
              ? [...taking].sort((a, b) => (counts(b)?.atoms ?? 0) - (counts(a)?.atoms ?? 0))[0]
              : taking[0];
        const rows = current.map((ref): SuperposeRow => {
          const c = counts(ref);
          const why = database ? 'its SIFTS mapping' : c?.atoms ? words(c) : 'nothing selected in it';
          const role = !taking.includes(ref) ? 'out' : ref === first ? 'reference' : 'moves';
          return { ref, label: label(ref), role, why };
        });
        const order = { reference: 0, moves: 1, out: 2 } as const;
        return rows.sort((a, b) => order[a.role] - order[b.role]);
      },
    );
    this.measurements = derive(scene.roots, (roots) =>
      roots.filter((n) => n.kind === 'measurement').map((n) => ({ ref: n.id, label: n.label })),
    );
    // the cuts and superpositions are read by their `list` commands: again after each step (an undo too)
    const reread = () => void this.refresh();
    this.#off.push(plugin.on('history', reread));
    // the measure kind follows the count picked (2: distance, 3: angle, 4: dihedral), as long as it is a geometric one
    const kindByCount = this.picked.subscribe((n: number) => {
      if (!byAtoms(this.measureKind.value)) return;
      const fit = MeasureKinds.find((k) => byAtoms(k[0]) && k[2] === n);
      if (fit) this.measureKind.set(fit[0]);
    });
    this.#off.push(() => kindByCount.unsubscribe());
  }

  /** Reads what the `list` commands know (cuts, superpositions); quietly nothing without them. */
  refresh(): Promise<void> {
    return this.#disposed ? Promise.resolve() : this.#refresh.run();
  }

  readonly #refresh = latestWins(() => this.#reread());
  #disposed = false;

  async #reread(): Promise<void> {
    const { plugin } = this.#host;
    const read = async <T>(id: string): Promise<T | undefined> => {
      if (!plugin.commands.get(id)) return undefined;
      const r = await (plugin.commands as unknown as Untyped).run(id, {});
      return r.ok ? (r.value as T) : undefined;
    };
    await this.clipping.refresh();
    const sup = await read<readonly Superposed[]>('superposition.list');
    if (sup && !this.#disposed) this.superposed.set(sup);
  }

  /** Opens a section (the bar's "Measure…", `view.show-section`); with `oneOpen` the others fold. */
  show(section: string | undefined): void {
    if (section && section in SectionTitles) this.toggle(section as SelectionSectionId, true);
  }

  /** A section opened or folded by the person; with `oneOpen` opening one folds the others. */
  toggle(id: SelectionSectionId, open: boolean): void {
    const now = this.open.value;
    if (open) this.open.set(this.#oneOpen ? [id] : now.includes(id) ? now : [...now, id]);
    else this.open.set(now.filter((x) => x !== id));
  }

  /** Every registered representation type for a layer's "On" (v5's list): read once from a representation's form. */
  async readTypes(): Promise<void> {
    const { plugin } = this.#host;
    if (!plugin.commands.get('scene.read-node')) return;
    const scene = plugin.models.scene;
    const find = (id: Ref): Ref | undefined => {
      for (const c of [...scene.children(id).value, ...scene.children(id, 'components').value]) {
        if (c.kind === 'representation') return c.id;
        const deeper = find(c.id);
        if (deeper) return deeper;
      }
      return undefined;
    };
    let repr: Ref | undefined;
    for (const r of scene.roots.value) if ((repr = find(r.id))) break;
    if (!repr) return;
    const r = await (plugin.commands as unknown as Untyped).run('scene.read-node', { node: repr });
    const type = (r.ok ? (r.value as { definition?: Record<string, unknown> } | null)?.definition?.type : undefined) as
      | { select?: { options: readonly (readonly [string, string])[] } }
      | undefined;
    if (type?.select?.options.length) this.layerOn.set(new ParamsFormModel(layerOnParams(type.select.options)));
  }

  /** A structure's label ("1CBS", "1CBS (2)"), else its ref. */
  label(ref: Ref): string {
    return this.#label(ref);
  }

  #run(id: string, args: object = {}, gesture?: string) {
    return this.#host.run(id, args, gesture ? { gesture } : undefined);
  }

  // --- The summary ------------------------------------------------------------------------------------------------

  focus = () => this.#run('focus.set', { target: 'selection' });
  clear = () => this.#run('selection.clear');
  selectOnCanvas = () => this.#run('selection.set-mode', { mode: 'select' });

  /** Saves the selection under the name typed ("Save as…"); closed after. */
  async saveAs(): Promise<StructResult | undefined> {
    const name = this.saving.value?.trim();
    if (!name) return undefined;
    const r = await this.#run('selection.save-named', { name });
    if (r.ok) this.saving.set(undefined);
    return r;
  }

  /** Why an action on the selection is greyed: nothing selected (the summary's row, its menu). */
  readonly needsSelection: ReadonlyState<string | undefined>;

  /**
   * The summary's row (viewer › Selection › Panel): the common actions on the selection, each a button; Expand to and
   * Around open their choices. Select all and Invert run with nothing selected; the others are greyed with the reason.
   */
  actions(): ContextMenuItem[] {
    const empty = this.#host.plugin.models.selection.summary.value.count.atoms === 0;
    const off = empty ? { disabled: Empty } : {};
    const run =
      (id: string, args: object = {}) =>
      () =>
        void this.#run(id, args);
    return [
      { id: 'all', label: 'Select all', icon: 'scan', run: run('selection.all') },
      { id: 'invert', label: 'Invert', icon: 'squares-exclude', run: run('selection.invert') },
      {
        id: 'expand',
        label: 'Expand to',
        icon: 'maximize',
        ...off,
        items: (
          [
            ['residue', 'residues'],
            ['chain', 'chains'],
            ['entity', 'entities'],
            ['structure', 'structures'],
          ] as const satisfies readonly (readonly [Granularity, string])[]
        ).map(([by, words]) => ({
          id: by,
          label: `Whole ${words}`,
          run: run('selection.expand', { by }),
        })),
        run() {},
      },
      {
        id: 'around',
        label: 'Around',
        icon: 'locate',
        ...off,
        items: [3, 5, 8].map((radius) => ({
          id: `r${radius}`,
          label: `Within ${radius} Å`,
          run: run('selection.around', { radius }),
        })),
        run() {},
      },
    ];
  }

  /**
   * The summary's menu (…, viewer › Selection › Panel): what is kept rather than done: the history, the named
   * selections, Save as…; then Subtract from every component (it edits the components, not the selection).
   */
  menu(): ContextMenuItem[] {
    const s = this.#host.plugin.models.selection;
    const empty = s.summary.value.count.atoms === 0;
    const off = (why: string | false) => (why ? { disabled: why } : {});
    const history = s.previous.value;
    const named = s.named.value;
    const run =
      (id: string, args: object = {}) =>
      () =>
        void this.#run(id, args);
    return [
      {
        id: 'previous',
        label: 'Previous selection',
        icon: 'undo-2',
        ...off(!history.length && 'No earlier selection'),
        run: run('selection.previous'),
      },
      {
        id: 'history',
        label: 'History',
        icon: 'history',
        ...off(!history.length && 'No earlier selection'),
        items: history.map((e, index) => ({
          id: `h${index}`,
          label: e.label,
          run: run('selection.restore', { index }),
        })),
        run() {},
      },
      {
        id: 'named',
        label: 'Named selections',
        icon: 'tag',
        ...off(!named.length && 'None saved yet'),
        items: named.map((n) => ({
          id: `n:${n.name}`,
          label: n.name,
          items: [
            { id: 'apply', label: 'Apply', run: run('selection.apply-named', { name: n.name }) },
            { id: 'remove', label: 'Remove', run: run('selection.remove-named', { name: n.name }) },
          ],
          run() {},
        })),
        run() {},
      },
      {
        id: 'save',
        label: 'Save as…',
        icon: 'save',
        ...off(empty && Empty),
        run: () => this.saving.set(this.summary.value.label),
      },
      {
        id: 'subtract',
        label: 'Subtract from every component',
        icon: 'squares-subtract',
        separated: true,
        ...off(empty && Empty),
        run: () => void this.subtractFromComponents(),
      },
    ];
  }

  // --- The sections' Apply ----------------------------------------------------------------------------------------

  /** Color: `representation.color` (the bar's sentence); the other kinds `representation.add-layer`. */
  applyLayer(): Promise<StructResult> {
    const kind = this.layerKind.value;
    const on = this.#types();
    if (kind === 'color')
      return this.#run('representation.color', { target: 'selection', color: this.color.value, ...on });
    const value = kind === 'substance' ? this.material.values.value : this.amount.values.value.value;
    return this.#run('representation.add-layer', { target: 'selection', kind, value, ...on });
  }

  /** Resets the kind on the selection (v5's Reset color, Reset material): a `clear` layer. */
  resetLayer(): Promise<StructResult> {
    const kind = this.layerKind.value;
    return this.#run('representation.add-layer', { target: 'selection', kind, value: 'clear', ...this.#types() });
  }

  #types(): { types?: readonly string[] } {
    const types = this.layerOn.value.values.value.representations;
    return types.length ? { types } : {};
  }

  removeLayer = (ref: Ref) => this.#run('representation.remove-layer', { ref });

  /** Clear all: every layer of the structures listed, one step (a group). */
  clearLayers(): Promise<StructResult> {
    const sel = this.structures.value;
    const refs = sel.length ? sel : this.#host.plugin.models.scene.current.value;
    return this.#group('Clear the style layers', (run) =>
      refs.map((structure) => run('representation.clear-layers', { structure })),
    );
  }

  /** v5's "Remove/subtract the selection from all components": every component of its structures, one step. */
  async subtractFromComponents(): Promise<StructResult> {
    const { plugin } = this.#host;
    const listed = await (plugin.commands as unknown as Untyped).run('component.list', {});
    const sel = new Set(this.structures.value);
    const scene = plugin.models.scene;
    const refs = ((listed.ok ? listed.value : []) as readonly { ref: Ref }[])
      .map((c) => c.ref)
      .filter((ref) => sel.has(scene.structureOf(ref) ?? ''));
    return this.#group('Subtract the selection from every component', (run) =>
      refs.map((ref) => run('component.modify', { ref, by: 'subtract' })),
    );
  }

  /** Runs in one group as the person's: one step, one undo; each run awaited in order. */
  #group(
    label: string,
    runs: (run: (id: string, args: object) => () => Promise<StructResult>) => (() => Promise<StructResult>)[],
  ): Promise<StructResult> {
    return (this.#host.plugin.commands as unknown as Grouped).group(
      label,
      async (scope) => {
        for (const r of runs((id, args) => () => scope.run(id, args))) {
          const o = await r();
          if (!o.ok) throw new Error(o.message);
        }
      },
      undefined,
      { origin: 'person' },
    );
  }

  showAs = () =>
    this.#run('representation.set', {
      target: 'selection',
      type: this.showType.value,
      ...(this.showMode.value === 'replace' ? { replace: true } : {}),
    });

  /**
   * Make a component: `component.add` of the selection, or with a type `representation.set` with its `label` (the
   * component it makes named, shown as the type): one step (v5's "Create component of selection with representation").
   */
  addComponent(): Promise<StructResult> {
    const label = this.componentName.value.trim();
    const type = this.componentType.value;
    if (type === 'none') return this.#run('component.add', { target: 'selection', label });
    return this.#run('representation.set', { target: 'selection', type, label });
  }

  /** A component's name from the selection's words ("8 residues"), typed over freely. */
  suggestName(): void {
    if (!this.componentName.value.trim()) this.componentName.set(this.summary.value.label);
  }

  measure = () => this.#run('measurement.add', { kind: this.measureKind.value });
  /** A picked part out of the picks only: what is selected stays (`selection.remove-addition`). */
  removePick = (index: number) => this.#run('selection.remove-addition', { index });
  /** A picked part to another place (a drag, or a step of the grip's arrows): the last ones are measured, in order (`selection.move-addition`). */
  movePick = (index: number, to: number) => this.#run('selection.move-addition', { index, to });
  /** The Measure tool on the canvas (`tool.set`), at the kind picked. */
  measureOnCanvas = () => this.#run('tool.set', { tool: 'measure', args: { kind: this.measureKind.value } });
  removeMeasurement = (ref: Ref) => this.#run('measurement.remove', { ref });

  /** The structures that take part, the reference first: the selection's (by database: every current one). */
  superposeStructures(): Ref[] {
    return this.superposeRows.value.filter((r) => r.role !== 'out').map((r) => r.ref);
  }

  async superpose(): Promise<StructResult> {
    const structures = this.superposeStructures();
    const method = this.method.value;
    const trace = method === 'by-chains' || method === 'by-tm-align' || method === 'by-database';
    const args =
      method === 'by-atoms'
        ? { reference: structures[0], target: 'selection' }
        : { structures, reference: structures[0], ...(trace ? { traceOnly: this.traceOnly.value } : {}) };
    const r = await this.#run(`superposition.${method}`, args);
    await this.refresh();
    return r;
  }

  unsuperpose = async (structure?: Ref) => {
    await this.#run('superposition.remove', structure ? { structure } : {});
    await this.refresh();
  };

  keepView = () => this.#run('focus.keep');
  /** Where the focus's options live: Scene's Focus group (viewer › Scene › Focus). */
  focusOptions = () => this.#run('view.open', { view: 'scene' });
  unfocus = () => this.#run('focus.clear');

  /** Ends it; a refresh in flight is awaited (it sets nothing after). */
  async dispose(): Promise<void> {
    this.#disposed = true;
    for (const off of this.#off.splice(0)) off();
    await this.#refresh.idle();
    await this.clipping.dispose();
  }
}

/** A part's count in words: "8 residues", "1 atom". */
function words(c: { atoms: number; residues: number }): string {
  if (c.atoms === 1) return '1 atom';
  return c.residues === 1 ? `1 residue (${c.atoms} atoms)` : `${c.residues} residues`;
}

interface Grouped {
  group(
    label: string,
    fn: (scope: { run(id: string, args: object): Promise<StructResult> }) => Promise<void>,
    hooks: undefined,
    options: { origin: 'person' },
  ): Promise<StructResult>;
}

interface Untyped {
  run(id: string, args: object): Promise<StructResult>;
}
