/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Selection panel's state, with no DOM (viewer › Selection): the summary, its row (Select all, Invert, Expand,
// Around) and its menu (history, named selections, Save as), the empty hint by mode, and the action sections in order,
// each with its form, its one Apply (its command on the selection) and why it is greyed. Every action is a command run
// as the person's; the view only draws this.

import { leadsTo } from '../leads.js';
import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { OwnAction } from '@molstar/ui/components/action/action';
import { Pending } from '@molstar/ui/components/button/pending';
import { LoadOnce } from '@molstar/ui/load-once';
import type { MenuItem } from '@molstar/ui/components/context-menu/context-menu';
import type { LayerItem, LayerListModel } from '../../parts/layer-row/layer-list-model.js';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import {
  type Granularity,
  LevelWords,
  noAtomsReason,
  type Ref,
  sceneDisplayLabels,
  type StructPlugin,
  type StructResult,
} from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';
import { StructLayerList } from '../looks/layer-list.js';
import { latestWins } from '@molstar/ui/commands/transactions';
import { ClippingSectionModel } from './clipping-model.js';
import { MeasureSectionModel } from './measure-model.js';
import { LayerColors, ShowTypes } from './selection-words.js';
import type { MoveSectionModel } from './move-model.js';
import type { SuperposeOptions, SuperposeSectionModel } from './superpose-model.js';
import type { EditRunOptions } from '../run-options.js';

export type { SuperposeMethod } from './superpose-model.js';

/** The action sections, in their order (viewer › Selection). */
export type SelectionSectionId = 'color' | 'show-as' | 'measure' | 'clipping' | 'move' | 'superpose';

export const SectionTitles: Readonly<Record<SelectionSectionId, string>> = {
  color: 'Color, transparency, glow',
  'show-as': 'Show as',
  measure: 'Measure and label',
  clipping: 'Clipping',
  move: 'Move',
  superpose: 'Superpose',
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
  readonly superposeReference?: SuperposeOptions['reference'];
}

export interface SelectionHost {
  readonly plugin: StructPlugin;
  /** A command as the person's (`viewer.run`): its result goes to the status line; a gesture's runs are one step. */
  run(id: string, args?: object, options?: EditRunOptions): Promise<StructResult>;
}

/** The summary block: what is selected in Mol* words, a line per structure. */
export interface SelectionSummaryView {
  readonly empty: boolean;
  /** Where, then how many: "A 23–38 · 16 residues", "ALA 23 A (8 atoms)" (the plugin's summary words). */
  readonly label: string;
  /** The words for a name (the plugin's `name`): the first range, "…" where more follow, then how many. */
  readonly name: string;
  /** "1CBS · A 23–38 · 16 residues", one per named structure. */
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

export { LayerColors, ShowTypes };

const MaterialParams = {
  metalness: PD.Numeric(0, { min: 0, max: 1, step: 0.01 }),
  roughness: PD.Numeric(1, { min: 0, max: 1, step: 0.01 }),
  bumpiness: PD.Numeric(0, { min: 0, max: 1, step: 0.01 }),
};
const AmountParams = { value: PD.Numeric(0.5, { min: 0, max: 1, step: 0.01 }) };
/**
 * Which representations a layer is on (v5's "representations"): none picked is every one; every registered type, by its
 * name (params §3's checklist, the one representations field).
 */
const layerOnParams = (types: readonly (readonly [string, string])[]) => ({
  representations: PD.MultiSelect<string>([], types, { emptyValue: 'All representations' }),
});
const Empty = 'Select something first';

/** With nothing selected and no viewer around: what a click does there now, and the text (viewer › Selection › In a page). */
function aloneText(canvas: boolean, picks: boolean, focuses: boolean): string {
  if (!canvas) return 'Type what to select.';
  if (picks) return 'Click the structure to pick, or type what to select.';
  return `${focuses ? 'Clicks focus now. ' : ''}Choose Select to pick on the structure, or type what to select.`;
}

export class SelectionPanelModel {
  readonly #host: SelectionHost;
  readonly #off: (() => void)[] = [];
  readonly summary: ReadonlyState<SelectionSummaryView>;
  /** The empty hint by mode, and whether it offers "Select on the canvas" (Interact). */
  readonly hint: ReadonlyState<{ readonly text: string; readonly selectOnCanvas: boolean } | undefined>;
  /** The open sections (one at a time with `oneOpen`, the default). */
  readonly open: State<readonly SelectionSectionId[]>;
  readonly #oneOpen: boolean;
  readonly #label: (ref: Ref) => string;
  /** Why each section's Apply is greyed now, or nothing. */
  readonly reason: Readonly<Record<SelectionSectionId, ReadonlyState<string | undefined>>>;
  /**
   * What a section that reads atoms uses when the selection holds other kinds too ("Colors the 2 residues; 14 volume
   * cells are not colored"), else nothing (viewer › Selection, a selection of any kind).
   */
  readonly uses: Readonly<Partial<Record<SelectionSectionId, ReadonlyState<string | undefined>>>>;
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

  // Show as: one card, Make a component its New component (the author, 2026-11-30; mocks › Show as)
  readonly showType = new State<string>('ball-and-stick');
  /**
   * Where it goes (the card's Action): Add beside what is shown, Replace what the selection is shown as
   * (`representation.set`'s `replace`), or a New component of the selection shown as the type (None: none).
   */
  readonly showAction = new State<'add' | 'replace' | 'component'>('add');
  /**
   * The new component's name as typed: emptied, it stays empty (a field being edited is never refilled); the
   * selection's words are its placeholder and the name at Apply. A new selection starts it empty again.
   */
  readonly componentName = new State('');
  /** The selection's words ("1TQN A 23–38 · 16 residues"): the name when none is typed (never "Nothing selected"). */
  readonly componentPlaceholder: ReadonlyState<string>;

  // Measure and label
  /** The Measure and label section (its own model: viewer › Selection › Panel, Measure and label). */
  readonly measure: MeasureSectionModel;

  // Clipping; Superpose
  /** The Clipping section (its own model: viewer › Selection › Clipping); none without the plugin's `Clipping`. */
  readonly clipping: ClippingSectionModel | undefined;
  /** The Move section, made the first time it is asked for (its own model and chunk: viewer › Selection › Panel, Move). */
  readonly #move = new LoadOnce(() => this.#makeMove());
  /** The Move section made, else none. */
  #moveMade: MoveSectionModel | undefined;
  /** The Superpose section, made the first time it is asked for (its own model and chunk: viewer › Selection › Panel, Superpose). */
  readonly #superpose = new LoadOnce(() => this.#makeSuperpose());
  #superposeMade: SuperposeSectionModel | undefined;
  readonly #superposeReference: SuperposeOptions['reference'];
  /** The section's results while it is made (the header's count). */
  readonly superposed = new State<readonly { readonly structure: Ref; readonly rmsd: number }[]>([]);
  readonly #superposeReason = new State<string | undefined>('Loading');

  /** What a press started, by section (`color`) or by its own name (`color:clear`): its control shows it. */
  readonly pending = new Pending();
  /** "Save as…" open with its name. */
  readonly saving = new State<string | undefined>(undefined);

  /**
   * `open`: the sections open, the host's, so a panel mounted again finds them; `alone`: in a page, where the mode and
   * the text are in the panel (viewer › Selection › In a page).
   */
  constructor(
    host: SelectionHost,
    options: SelectionPanelOptions = {},
    { open, alone }: { readonly open?: State<readonly SelectionSectionId[]>; readonly alone?: boolean } = {},
  ) {
    this.#host = host;
    this.open = open ?? new State<readonly SelectionSectionId[]>(['color']);
    this.clipping =
      'clipping' in host.plugin.models
        ? new ClippingSectionModel({
            plugin: host.plugin,
            run: (id, args, options) => host.run(id, args, options),
          })
        : undefined;
    const { plugin } = host;
    const selection = plugin.models.selection;
    const scene = plugin.models.scene;
    const named = options.summary?.namedStructures ?? 3;
    this.#oneOpen = options.oneOpen ?? true;
    // EC-32: two of one name told apart ("1CBS", "1CBS (2)")
    const labels = derive(scene.roots, (roots) => sceneDisplayLabels(roots));
    const label = (ref: Ref) => labels.value.get(ref) ?? scene.get(ref)?.label ?? ref;
    this.#label = label;
    this.structures = derive(selection.summary, (s) => s.structures);
    this.summary = derive([selection.summary, selection.byStructure, selection.nodes], (s, by, nodes) => {
      // a line per structure, then per node of another kind ("EMD-1832 · 14 volume cells"); a part's words made only
      // for a line shown, and only when read (plugin › Selection, Words)
      const counted = [
        ...[...by].filter(([, p]) => p.count.atoms > 0).map(([ref, p]) => [ref, () => p.words] as const),
        ...[...nodes].map(([ref, n]) => [ref, () => n.words] as const),
      ];
      // the count said once (styles §8.5, actions vs content): one part's line names where only, the summary's label
      // already says how many; several parts each say theirs
      let lines: readonly string[] | undefined;
      return {
        empty: s.empty,
        get label() {
          return s.label;
        },
        get name() {
          return s.name;
        },
        get lines() {
          return (lines ??= counted
            .slice(0, named)
            .map(([ref, words]) => (counted.length === 1 ? label(ref) : `${label(ref)} · ${words()}`)));
        },
        more: Math.max(0, counted.length - named),
      };
    });
    // the new component's name: the selection's words unless typed; a new selection drops what was typed for the last
    this.componentPlaceholder = derive(this.summary, (s) => SelectionPanelModel.nameOf(s));
    const following = this.summary.subscribe(() => this.componentName.set(''));
    // Show as's Type: None is a New component's only; leaving it, the type is a representation again (never a silent
    // mapping at Apply)
    const leaving = this.showAction.subscribe((a) => {
      if (a !== 'component' && this.showType.value === 'none') this.showType.set('ball-and-stick');
    });
    this.#off.push(
      () => following.unsubscribe(),
      () => leaving.unsubscribe(),
    );
    this.hint = derive([selection.summary, selection.mode, plugin.canvas], (s, mode, canvas) =>
      !s.empty
        ? undefined
        : alone
          ? {
              text: aloneText(canvas.status !== 'none', mode === 'select', 'focus' in plugin.models),
              selectOnCanvas: false,
            }
          : mode === 'interact'
            ? {
                text: 'Clicks on the canvas focus now. Switch to Select to pick atoms and residues, or pick residues in the sequence.',
                selectOnCanvas: true,
              }
            : {
                text: 'Click to add, click again to remove, Shift+click a range; or type a target (⌘K).',
                selectOnCanvas: false,
              },
    );
    const empty = derive(selection.summary, (s) => s.empty);
    // the sections that read atoms: greyed with why when the selection holds only other kinds
    const noAtoms = derive(selection.summary, (s) =>
      s.empty ? Empty : s.atoms ? undefined : noAtomsReason(s.others!),
    );
    // Expand to and Around read every part: greyed only with nothing selected
    this.needsSelection = derive(empty, (e) => (e ? Empty : undefined));
    this.#superposeReference = options.superposeReference;
    const has = (id: string) => plugin.commands.get(id) !== undefined;
    const missing = (id: string, what: string) => (has(id) ? undefined : `${what} is not available here`);
    const ifNoAtoms = (id: string, what: string) => derive(noAtoms, (r) => missing(id, what) ?? r);
    const uses = (verb: string, left: string) =>
      derive(selection.summary, (s) =>
        s.atoms && s.others ? `${verb} the ${s.atoms}; ${s.others}: ${left}` : undefined,
      );
    this.uses = {
      color: uses('Colors', 'not colored'),
      'show-as': uses('Shows', 'not shown as it'),
      measure: uses('Measures', 'not measured'),
      move: uses('Moves', 'not moved'),
      superpose: uses('Superposes', 'not superposed'),
    };
    this.reason = {
      color: ifNoAtoms('representation.color', 'Coloring'),
      'show-as': derive(
        [ifNoAtoms('representation.set', 'Show as'), noAtoms, this.showAction, this.componentName, this.summary],
        // the selection's words are the name with nothing typed: there are some while something is selected (read
        // only where drawn)
        (r, na, act, typed, s) =>
          act !== 'component'
            ? r
            : na
              ? na
              : typed.trim() || !s.empty
                ? missing('component.add', 'Making a component')
                : 'Name the component',
      ),
      // no Apply: a kind's row adds it (its own reason, `MeasureSectionModel.kinds`)
      measure: derive(empty, () => missing('measurement.add', 'Measuring')),
      // + Add cuts what the selection is drawn as, or with nothing selected everything drawn
      clipping: this.clipping
        ? derive([empty, this.clipping.types, this.clipping.chosen], (e, types, chosen) =>
            !e && types.length > 0 && chosen.length === 0 ? 'Pick a type to cut' : undefined,
          )
        : derive(empty, () => missing('clipping.add', 'Clipping')),
      // no Apply: its numbers and handles are its actions
      move: derive(empty, () => missing('move.set', 'Moving')),
      // its own model's: why it cannot superpose now
      superpose: this.#superposeReason,
    };
    // the layers of the selection's structures, else of every current one (one list model for every view, viewer › Looks)
    const where = derive([this.structures, scene.current], (sel, cur) => (sel.length ? sel : cur));
    const layers = new StructLayerList(plugin, where, label, {
      run: (id, args) => this.#run(id, args),
      clear: () => this.clearLayers(),
    });
    this.#off.push(() => layers.dispose());
    this.layers = layers.layers;
    this.layerList = layers.model;
    // the cuts and superpositions are read by their `list` commands: again after each step (an undo too)
    const reread = () => void this.refresh();
    this.#off.push(plugin.on('history', reread));
    this.measure = new MeasureSectionModel({ plugin, run: (id, args, o) => host.run(id, args, o), label });
  }

  /** Reads what the `list` commands know (cuts, measurements, superpositions); quietly nothing without them. */
  refresh(): Promise<void> {
    return this.#disposed ? Promise.resolve() : this.#refresh.run();
  }

  readonly #refresh = latestWins(() => this.#reread());
  #disposed = false;

  async #reread(): Promise<void> {
    await Promise.all([this.clipping?.refresh(), this.measure.refresh(), this.#moveMade?.refresh()]);
  }

  /** The Move section's model, loaded and made once (the start bundle carries none of it). */
  moveSection(): Promise<MoveSectionModel> {
    return this.#move.load();
  }

  async #makeMove(): Promise<MoveSectionModel> {
    const { MoveSectionModel } = await import('./move-model.js');
    const { plugin } = this.#host;
    const m = new MoveSectionModel({
      plugin,
      run: (id, args, o) => this.#host.run(id, args, o),
      structures: this.structures,
    });
    this.#moveMade = m;
    if (this.#disposed) await m.dispose();
    else await m.refresh();
    return m;
  }

  /** The Superpose section's model, loaded and made once (the start bundle carries none of it). */
  superposeSection(): Promise<SuperposeSectionModel> {
    return this.#superpose.load();
  }

  async #makeSuperpose(): Promise<SuperposeSectionModel> {
    const { SuperposeSectionModel } = await import('./superpose-model.js');
    const { plugin } = this.#host;
    const m = new SuperposeSectionModel(
      { plugin, run: (id, args, o) => this.#host.run(id, args, o), label: this.#label },
      { reference: this.#superposeReference },
    );
    this.#superposeMade = m;
    if (this.#disposed) {
      await m.dispose();
      return m;
    }
    this.#off.push(
      m.reason.listen((r) => this.#superposeReason.set(r)),
      m.superposed.listen((l) => this.superposed.set(l)),
    );
    this.#superposeReason.set(m.reason.value);
    await m.refresh();
    this.superposed.set(m.superposed.value);
    return m;
  }

  async superpose(): Promise<StructResult> {
    return (await this.superposeSection()).superpose();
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

  /** Whether the plugin frames a selection (`Focus`). */
  get canFocus() {
    return this.#host.plugin.commands.get('focus.set') !== undefined;
  }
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
  actions(): (OwnAction & MenuItem)[] {
    // Expand to and Around read every part (plugin › Selection › A selection of any kind); Expand's levels but
    // Structure are atoms': over other kinds only they say why
    const summary = this.#host.plugin.models.selection.summary.value;
    const off = summary.empty ? { reason: Empty } : {};
    const atomsOnly = (by: Granularity) =>
      by !== 'structure' && !summary.empty && !summary.atoms
        ? { reason: `No ${LevelWords[by][1]} in ${summary.others}: Whole structures makes each whole` }
        : {};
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
          ...atomsOnly(by),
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
  menu(): MenuItem[] {
    const s = this.#host.plugin.models.selection;
    const empty = s.summary.value.count.atoms === 0;
    const off = (why: string | false) => (why ? { reason: why } : {});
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
    const form = this.layerOn.value;
    const types = form.values.value.representations;
    // every one picked (All) is none: a type registered later is on too
    const all = (form.params.representations as PD.MultiSelect<string>).options.length;
    return types.length && types.length < all ? { types } : {};
  }

  removeLayer = (ref: Ref) => this.#run('representation.remove-layer', { ref });

  /** Clear all: every layer of the structures listed, one step (a group). */
  clearLayers(): Promise<StructResult> {
    const sel = this.structures.value;
    const refs = sel.length ? sel : this.#host.plugin.models.scene.current.value;
    return this.#group('Clear the parts’ styles', (run) =>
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

  /** Show as's Apply: Add or Replace (`representation.set`), or a New component (`addComponent`). */
  showAs = () =>
    this.showAction.value === 'component'
      ? this.addComponent()
      : this.#run('representation.set', {
          target: 'selection',
          type: this.showType.value,
          ...(this.showAction.value === 'replace' ? { replace: true } : {}),
        });

  /**
   * Make a component: `component.add` of the selection, or with a type `representation.set` with its `label` (the
   * component it makes named, shown as the type): one step (v5's "Create component of selection with representation").
   */
  addComponent(): Promise<StructResult> {
    const label = this.componentName.value.trim() || this.componentPlaceholder.value;
    const type = this.showType.value;
    if (type === 'none') return this.#run('component.add', { target: 'selection', label });
    return this.#run('representation.set', { target: 'selection', type, label });
  }

  /** The name typed; emptied, it stays empty while edited (the selection's words its placeholder and the name). */
  typeName(name: string): void {
    this.componentName.set(name);
  }

  /** The selection's words for a name ("1TQN A 23–38 · 16 residues"): where, then how many; none with nothing selected. */
  static nameOf(s: SelectionSummaryView): string {
    return s.empty ? '' : [s.lines.length === 1 ? s.lines[0] : '', s.name].filter(Boolean).join(' ');
  }

  keepView = () => this.#run('focus.keep');
  /** Whether the page has Scene. */
  get hasScene() {
    return leadsTo(this.#host.plugin, 'core.tab.scene');
  }
  /** Scene, where a representation is removed from its row (Show as's hint). */
  openScene = () => this.#run('view.open', { view: 'scene' });
  unfocus = () => this.#run('focus.clear');

  /** Ends it; a refresh in flight is awaited (it sets nothing after). */
  async dispose(): Promise<void> {
    this.#disposed = true;
    for (const off of this.#off.splice(0)) off();
    await this.#refresh.idle();
    await this.clipping?.dispose();
    await this.measure.dispose();
    // one still loading is disposed as it comes
    await this.#superposeMade?.dispose();
    await this.#moveMade?.dispose();
  }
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
