/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The canvas's and the sequence band's menus, with no DOM (viewer › Selection › Menus): what each kind of thing offers,
// under the actions' ids and as a host's overrides leave them. They need a plugin and a way to run a command, no viewer:
// a canvas or a band alone has them too. A row that leads to a view is there only where the page has the view.

import { type ReadonlyState, State } from '@molstar/core/reactive';
import type { ActionSource } from '@molstar/ui/components/action/action';
import type { MenuItem } from '@molstar/ui/components/context-menu/context-menu';
import { ContextMenus } from '@molstar/ui/components/context-menu/routes';
import type {
  NodeKind,
  NodePart,
  Ref,
  SceneNode,
  ScenePick,
  StructPlugin,
  StructResult,
  Target,
  TargetInput,
} from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';
import { commandKey } from '../../keys.js';
import { type ActionContext, DefaultPieces, type Pieces, type StructPieceId } from '../../pieces.js';
import type { MenuRowContext, MenuRowPlace } from '../../spec.js';
import type { LevelUnit } from '../../parts/iso-level/units.js';
import { leadsTo } from '../leads.js';
import { ParticleRowsCode } from '../particles/scene-particles.js';
import { SceneRowActions } from '../scene/row-action-parts.js';
import { changedParts, RowActions, type RowsOn } from '../scene/row-actions.js';
import { VolumeRowsCode } from '../scene/scene-density.js';
import { hexOf as hex } from '../volume/volume-words.js';
import { holdsFocus, holdsSelection } from './in-selection.js';
import { LayerColors, ShowTypes } from './selection-words.js';
import { toolOf } from './tool-of.js';

export const SelectionView = 'core.tab.selection';

/** What the menus are over: a viewer, or a canvas or a band alone. */
export interface StageMenuHost {
  readonly plugin: StructPlugin;
  /** Runs a command as the person's. */
  run(id: string, args?: object): Promise<StructResult>;
  /** Whether the legends show over the canvas (viewer › Looks): the canvas menu's Hide or Show legends. */
  readonly legends?: ReadonlyState<boolean>;
  /** The page's and the extensions' rows (viewer › Places, Menu rows). */
  rows?(place: MenuRowPlace, on: MenuRowContext): MenuItem[];
  /** The actions as the host's overrides leave them (viewer › Composition, Pieces). */
  readonly pieces?: Pieces;
  /** Puts a text on the clipboard; none where there is none. */
  copy?(text: string): void;
}

/**
 * A menu's own row. What its press needs is named, by the row's own `command` or before it: the commands it runs, else
 * whether it can (where a row leads to). A row that names neither does not compile: none is there that does nothing.
 */
export type MenuRow =
  | false
  | (MenuItem & { readonly command: string })
  | readonly [needs: string | readonly string[] | boolean, row: MenuItem];
/** Told the states a list of rows depends on. */
export type Watch = (state: ReadonlyState<unknown>) => void;

/**
 * The rows kept, each under its action's id (`<of>.<id>`) as a host's override leaves it, where what its press runs is
 * there (viewer › Composition, Pieces: a host's press needs none).
 */
export function keptRows(
  host: StageMenuHost,
  of: 'core.atom' | 'core.selection' | 'core.canvas',
  rows: readonly MenuRow[],
  target?: TargetInput,
  watch?: Watch,
): MenuItem[] {
  const { plugin, pieces = DefaultPieces } = host;
  const on = (): ActionContext => ({
    plugin,
    run: (id, args) => host.run(id, args),
    ...(target === undefined ? {} : { target }),
  });
  return rows.flatMap((x) => {
    if (!x) return [];
    const [needs, r] = Array.isArray(x) ? (x as [string | string[] | boolean, MenuItem]) : [[], x as MenuItem];
    const able =
      needs !== false &&
      (needs === true || [needs].flat().every((id) => plugin.commands.offers(id))) &&
      (!r.command || plugin.commands.offers(r.command, r.values));
    return pieces.row(`${of}.${r.id}` as StructPieceId, r, on, { able, watch }) ?? [];
  });
}

/** Groups of rows as one list, a divider before each but the first. */
const grouped = (...groups: readonly MenuItem[][]): MenuItem[] =>
  groups
    .filter((g) => g.length)
    .flatMap((g, i) => (i === 0 ? g : [{ ...g[0], separated: true } as MenuItem, ...g.slice(1)]));

/** What a row runs, wrapped: the selection's menu checks the selection is still there first. */
type Guard = (f: () => unknown) => () => void;
const run: Guard = (f) => () => void f();

/** Atoms a menu opened on: a pick or the focused thing; `atom`: the one under the pointer (Measure from here). */
export interface StageThing {
  readonly kind: 'atom';
  readonly target: Target;
  readonly label: string;
  readonly atom?: Target;
  /** It was pointed at in the sequence band. */
  readonly band?: boolean;
}

/** A part of a volume, a shape or a particle list a menu opened on. */
export interface StageNode {
  readonly kind: 'node';
  readonly part: NodePart;
  readonly node: NodeKind;
  readonly label: string;
  /** What Add representation offers it. */
  readonly adds?: readonly MenuItem[];
}

/**
 * What a menu is about (viewer › Selection › Menus): a thing, nothing (the canvas's, the band's), or the selection the
 * thing is in (`on`: the step one up from the thing's own menu).
 */
export type StageMenuTarget =
  | StageThing
  | StageNode
  | { readonly kind: 'canvas' }
  | { readonly kind: 'sequence' }
  | { readonly kind: 'selection'; readonly on?: StageThing };

/** The rows of each menu (viewer › Selection › Menus), in the one order: the thing, the selection, the rest. */
export class StageMenuRows {
  readonly #host: StageMenuHost;
  readonly #nodes: RowActions;

  constructor(host: StageMenuHost) {
    this.#host = host;
    this.#nodes = new RowActions(changedParts(SceneRowActions, host.pieces ?? DefaultPieces));
  }

  #run(id: string, args: object = {}) {
    return this.#host.run(id, args);
  }

  #extra(place: MenuRowPlace, on: MenuRowContext): MenuItem[] {
    return this.#host.rows?.(place, on) ?? [];
  }

  /** The canvas's other mode: what a click does next, its key said. */
  #modeRow(): MenuRow {
    const { plugin } = this.#host;
    if (!plugin.models.selection) return false;
    const mode = plugin.models.selection.mode.value === 'select' ? 'interact' : 'select';
    return [
      'selection.set-mode',
      {
        id: 'mode',
        label: mode === 'select' ? 'Select mode' : 'Interact mode',
        icon: mode === 'select' ? 'mouse-pointer-click' : 'rotate-3d',
        keys: commandKey(plugin, 'selection.set-mode'),
        run: () => void this.#run('selection.set-mode', { mode }),
      },
    ];
  }

  #clearFocusRow(): MenuRow {
    return [
      'focus.clear',
      {
        id: 'clear-focus',
        label: 'Clear focus',
        icon: 'locate-off',
        // Escape ends it too (plugin › Focus › Escape)
        keys: commandKey(this.#host.plugin, 'focus.escape'),
        run: () => void this.#run('focus.clear'),
      },
    ];
  }

  /**
   * Color…: a swatch per color, `representation.color` on the target (an atom's, the selection); `on` wraps each run
   * (the selection's menu: `#ifSelected`).
   */
  #colorRow(target: TargetInput, on: Guard = run): MenuItem {
    return {
      id: 'color',
      label: 'Color…',
      icon: 'palette',
      items: LayerColors.map(([color, label]) => ({
        id: `c${color}`,
        label,
        picture: { color: hex(color) },
        run: on(() => this.#run('representation.color', { target, color })),
      })),
      run() {},
    };
  }

  /** Show as…: a row per representation type, `representation.set` on the target. */
  #showAsRow(target: TargetInput, on: Guard = run): MenuItem {
    return {
      id: 'show-as',
      label: 'Show as…',
      icon: 'shapes',
      items: ShowTypes.map(([type, label]) => ({
        id: type,
        label,
        run: on(() => this.#run('representation.set', { target, type })),
      })),
      run() {},
    };
  }

  #looks(target: TargetInput, on: Guard = run): MenuRow[] {
    return [
      ['representation.color', this.#colorRow(target, on)],
      ['representation.set', this.#showAsRow(target, on)],
      [
        'representation.hide',
        {
          id: 'hide',
          label: 'Hide',
          icon: 'eye-off',
          run: on(() => this.#run('representation.hide', { target })),
        },
      ],
    ];
  }

  /**
   * A thing's menu (a right click on it, a press held on touch): what is done to it, the selection, a measurement, the
   * rest. Its Focus is Clear focus on what is focused.
   */
  atom(thing: StageThing): MenuItem[] {
    const { target, atom, band } = thing;
    const { plugin, copy } = this.#host;
    const kept = (rows: readonly MenuRow[]) => keptRows(this.#host, 'core.atom', rows, target);
    const address = addressOf(plugin, target);
    return grouped(
      kept([
        holdsFocus(plugin, atom ?? target)
          ? this.#clearFocusRow()
          : { id: 'focus', label: 'Focus', icon: 'focus', command: 'focus.set', values: { target } },
        {
          id: 'surroundings',
          label: 'Show surroundings',
          icon: 'locate',
          command: 'focus.set',
          values: { target, frame: false },
        },
        ...this.#looks(target),
      ]),
      kept([
        { id: 'select', label: 'Select', icon: 'mouse-pointer-click', command: 'selection.set', values: { target } },
        // with nothing to add to, it would be Select
        plugin.models.selection?.summary.value.empty === false && {
          id: 'add',
          label: 'Add to selection',
          icon: 'plus',
          command: 'selection.add',
          values: { target },
        },
      ]),
      kept([
        atom !== undefined && [
          ['tool.set', 'tool.pick', 'measurement.start'],
          { id: 'measure', label: 'Measure from here', icon: 'ruler', run: () => void this.#measure(atom) },
        ],
      ]),
      band ? this.#sequenceFit(true) : [],
      band ? this.#extra('sequence-menu', { target }) : [],
      this.#extra('atom-menu', { target }),
      kept([
        { id: 'component', label: 'Make a component', icon: 'layers', command: 'component.add', values: { target } },
        [
          true,
          {
            id: 'copy',
            label: 'Copy address',
            icon: 'copy',
            ...(!copy
              ? { reason: 'No clipboard here' }
              : address === undefined
                ? { reason: 'No address names exactly this' }
                : {}),
            run: () => address !== undefined && copy?.(address),
          },
        ],
      ]),
      kept([this.#modeRow()]),
    );
  }

  /** The atom a pick of the measurement running (its kind kept); else the tool on at its last kind, this its first. */
  async #measure(atom: Target) {
    const on = toolOf(this.#host.plugin).value?.id === 'measure';
    if (on || (await this.#run('tool.set', { tool: 'measure' })).ok) await this.#run('tool.pick', { target: atom });
  }

  /** A volume's, a shape's or a particle list's menu: its Scene row's actions, and those on the part pointed at. */
  node(on: StageNode): MenuItem[] {
    const { plugin } = this.#host;
    const { scene } = plugin.models;
    const id = on.part.node;
    const structure = scene.structureOf(id);
    const row = { kind: on.node, key: id, ...(structure ? { structure } : {}) };
    return this.#nodes.menu({
      ...this.#rowsOn(),
      rows: [{ ...row, id }],
      part: on.part,
      ...(on.adds ? { adds: on.adds } : {}),
      extra: () => this.#extra('node-menu', { row, node: scene.get(id) as SceneNode }),
    });
  }

  #rowsOn(): Pick<RowsOn, 'plugin' | 'run'> {
    return { plugin: this.#host.plugin, run: (id, args) => this.#run(id, args) };
  }

  /** The band's menu off its letters: the whole sequence, then its Scene row's actions. */
  sequence(): MenuItem[] {
    const structure = this.#host.plugin.models.sequence?.structure.value;
    // a loaded SeqViewSpec has no row in Scene
    if (structure === undefined) return grouped(this.#sequenceFit(false), this.#extra('sequence-menu', {}));
    const row = { kind: 'group:sequence', key: `${structure}/sequence`, structure };
    return this.#nodes.menu({
      ...this.#rowsOn(),
      rows: [row],
      extra: () => [...this.#extra('node-menu', { row }), ...this.#extra('sequence-menu', { row })],
    });
  }

  /** Show the whole sequence; `zoomed`: only while part of it shows. */
  #sequenceFit(zoomed: boolean): MenuItem[] {
    const { sequence } = this.#host.plugin.models;
    if (!sequence || (zoomed && !sequence.zoomed)) return [];
    const structure = sequence.structure.value;
    const row = { kind: 'group:sequence', key: 'sequence', ...(structure ? { structure } : {}) };
    const fit = this.#nodes.item({ ...this.#rowsOn(), rows: [row] }, 'core.sequence.fit');
    return fit ? [fit] : [];
  }

  /**
   * A row of the selection's menu runs only while the selection has atoms: cleared while the menu was open, it says so
   * in the log (`struct.selection.empty`, the selection's own words) rather than failing in its command.
   */
  #ifSelected: Guard = (f) => () => {
    const { plugin } = this.#host;
    const { selection } = plugin.models;
    if (selection.summary.value.empty) {
      plugin.models.log.write({
        text: selection.noAtoms() ?? 'The selection is empty: select something first',
        kind: 'warning',
        code: 'struct.selection.empty',
      });
      return;
    }
    void f();
  };

  /** The selection in the bar's words ("3 residues"): its menu's title. */
  get label(): string {
    return this.#host.plugin.models.selection.summary.value.label;
  }

  /**
   * The selection's menu (viewer › Selection › Menus, context-menu §3 `inSelection`): every row acts on the set
   * (`target: 'selection'`); `thing`: what in it was pointed at, which can be taken out.
   */
  selection(thing?: StageThing): MenuItem[] {
    const kept = (rows: readonly MenuRow[], target: TargetInput = 'selection') =>
      keptRows(this.#host, 'core.selection', rows, target);
    const on = this.#ifSelected;
    const atoms = this.#host.plugin.models.selection.hasAtoms;
    return grouped(
      kept([
        [
          'focus.set',
          {
            id: 'focus',
            label: 'Focus',
            icon: 'focus',
            run: on(() => this.#run('focus.set', { target: 'selection' })),
          },
        ],
        // what reads atoms is not there over other kinds only
        ...(atoms ? this.#looks('selection', on) : []),
      ]),
      [
        ...(thing
          ? kept(
              [
                [
                  'selection.remove',
                  {
                    id: 'remove',
                    label: 'Remove this from the selection',
                    icon: 'minus',
                    run: on(() => this.#run('selection.remove', { target: thing.target })),
                  },
                ],
              ],
              thing.target,
            )
          : []),
        ...kept([
          [
            'selection.clear',
            {
              id: 'clear',
              label: 'Clear selection',
              icon: 'square-dashed-x',
              run: () => void this.#run('selection.clear'),
            },
          ],
          this.#modeRow(),
        ]),
      ],
      this.sections(),
    );
  }

  /** What opens the selection in its panel, a section each, an extension's rows, then the panel. */
  sections(): MenuItem[] {
    const { plugin } = this.#host;
    const kept = (rows: readonly MenuRow[]) => keptRows(this.#host, 'core.selection', rows, 'selection');
    const section = (id: string, label: string, s: string, icon: MenuItem['icon']): MenuRow => [
      leadsTo(plugin, SelectionView, s),
      { id, label, icon, command: 'view.show-section', values: { view: SelectionView, section: s } },
    ];
    return [
      ...kept([
        // Make a component is Show as's New component (one card, the author, 2026-11-30)
        section('component', 'Make a component…', 'show-as', 'layers'),
        section('measure', 'Measure…', 'measure', 'ruler'),
        section('clip', 'Clip…', 'clipping', 'scissors'),
      ]),
      ...this.#extra('summary-menu', { target: 'selection' }),
      ...kept([
        [
          leadsTo(plugin, SelectionView),
          {
            id: 'more',
            label: 'More in Selection',
            icon: 'mouse-pointer-click',
            separated: true,
            command: 'view.open',
            values: { view: SelectionView },
          },
        ],
      ]),
    ];
  }

  /** The canvas's own menu (a right click on nothing), by what is focused, what is selected and the mode. */
  canvas(): MenuItem[] {
    const { plugin, legends } = this.#host;
    const kept = (...rows: MenuRow[]) => keptRows(this.#host, 'core.canvas', rows);
    const selected = plugin.models.selection?.summary.value.empty === false;
    return grouped(
      kept(plugin.models.focus?.current.value !== undefined && this.#clearFocusRow()),
      kept(
        selected && {
          id: 'focus-selection',
          label: 'Focus the selection',
          icon: 'focus',
          command: 'focus.set',
          values: { target: 'selection' },
        },
        selected && [
          'selection.clear',
          {
            id: 'clear-selection',
            label: 'Clear selection',
            icon: 'square-dashed-x',
            run: () => void this.#run('selection.clear'),
          },
        ],
        this.#modeRow(),
        { id: 'select-all', label: 'Select all', icon: 'scan', command: 'selection.all' },
      ),
      kept(
        { id: 'reset-camera', label: 'Reset camera', icon: 'refresh-cw', command: 'camera.reset' },
        { id: 'previous-view', label: 'Previous view', icon: 'undo-2', command: 'camera.back' },
      ),
      kept(
        legends !== undefined && [
          'view.legends',
          {
            id: 'legends',
            label: legends.value ? 'Hide legends' : 'Show legends',
            icon: 'swatch-book',
            run: () => void this.#run('view.legends', { show: !legends.value }),
          },
        ],
      ),
      kept({ id: 'export', label: 'Export image…', icon: 'image', command: 'view.export' }),
      this.#extra('canvas-menu', {}),
    );
  }
}

/** A thing's name in the narrow button's words: without its chain ("GLU 12" of "GLU 12 · Chain A"). */
const shortLabel = (label: string) => label.split(' · Chain ')[0] || label;

/** A menu's title for atoms, the one short name (`targets.nameOf`), else `label`: atoms gone since they were named. */
function titleOf(plugin: StructPlugin, target: Target, label: string): string {
  try {
    return plugin.targets.nameOf(target);
  } catch {
    return label;
  }
}

/** The text that reads back to exactly these atoms; none where there is none, or they are gone. */
function addressOf(plugin: StructPlugin, target: Target): string | undefined {
  try {
    return plugin.targets.addressOf(target);
  } catch {
    return undefined;
  }
}

/**
 * The menus by kind (context-menu §3): at most nine rows each, the rest under More… (the default cut: GATE 2, question
 * 4). A thing in the selection opens the selection's, titled in the bar's words, its rows on the set; its path is [the
 * selection, the thing], so the title row's narrow (Alt+↓) opens the thing's own menu at the same point, and its widen
 * (Alt+↑) comes back.
 */
export function stageMenus(host: StageMenuHost, rows = new StageMenuRows(host)): ContextMenus<StageMenuTarget> {
  const menus = new ContextMenus<StageMenuTarget>({
    source: host.plugin.commands as ActionSource,
    kindOf: (t) => t.kind,
    inSelection: (t) => t.kind === 'atom' && holdsSelection(host.plugin, t.atom ?? t.target),
    selectionKind: 'selection',
  });
  const labelled = (t: StageMenuTarget) => ('label' in t ? t.label : undefined);
  menus.route('atom', { rows: (t) => (t.kind === 'atom' ? rows.atom(t) : []), title: labelled });
  menus.route('node', { rows: (t) => (t.kind === 'node' ? rows.node(t) : []), title: labelled });
  menus.route('canvas', { rows: () => rows.canvas() });
  menus.route('sequence', { rows: () => rows.sequence(), title: () => 'Sequence' });
  // the thing the selection's menu opened on: the pick itself (opened on it), or the one it widened from
  const thingOf = (t: StageMenuTarget) => (t.kind === 'atom' ? t : t.kind === 'selection' ? t.on : undefined);
  menus.route('selection', {
    rows: (t) => rows.selection(thingOf(t)),
    title: () => rows.label,
    steps: (t) => {
      const thing = thingOf(t);
      if (!thing) return undefined;
      const selection = rows.label;
      return {
        steps: [
          { level: selection, id: 'selection', label: selection },
          { level: shortLabel(thing.label), id: 'thing', label: thing.label },
        ],
        at: 0,
        target: (_step, i) => (i === 0 ? { kind: 'selection', on: thing } : thing),
      };
    },
  });
  return menus;
}

/** Whether the atoms are where they were: in one of the structures named, all of them gone with it or remade. */
function atomsThere(plugin: StructPlugin, target: Target): boolean {
  try {
    return plugin.targets.resolve(target).byStructure.size > 0;
  } catch {
    return false;
  }
}

/** Closes a menu as what it is about goes, removed or replaced by anyone (viewer › Selection › Menus); returns its end. */
export function asItGoes(plugin: StructPlugin, t: StageMenuTarget, close: () => void): () => void {
  const { scene, selection } = plugin.models;
  const watch = (state: ReadonlyState<unknown> | undefined, there: () => boolean) =>
    state?.subscribe(() => !there() && close());
  const thing = t.kind === 'selection' ? t.on : t;
  const subs = [
    t.kind === 'selection' && watch(selection?.summary, () => !selection!.summary.value.empty),
    thing?.kind === 'atom' && watch(scene.roots, () => atomsThere(plugin, thing.target)),
    thing?.kind === 'node' && watch(scene.node(thing.part.node), () => scene.get(thing.part.node) !== undefined),
    t.kind === 'sequence' && watch(scene.roots, () => scene.roots.value.some((n) => n.kind === 'structure')),
  ];
  return () => {
    for (const s of subs) if (s) s.unsubscribe();
  };
}

/** What is under a point of the canvas (CSS px from its top-left): `scene.pick`, a read; nothing, the canvas. */
export async function canvasTargetAt(
  host: StageMenuHost,
  point: readonly [x: number, y: number],
): Promise<StageMenuTarget> {
  const { plugin } = host;
  const pick = async (granularity?: string) => {
    if (!plugin.commands.get('scene.pick') || plugin.views.value.length === 0) return null;
    const r = await (plugin.commands as unknown as Untyped).run('scene.pick', {
      point,
      ...(granularity ? { granularity } : {}),
    });
    return r.ok ? ((r.value as ScenePick | null) ?? null) : null;
  };
  const hit = await pick();
  if (!hit) return { kind: 'canvas' };
  if (hit.part)
    return {
      kind: 'node',
      part: hit.part,
      node: hit.kind,
      label: hit.label,
      adds: await addsOf(host, hit.part.node, hit.kind),
    };
  const atom = (await pick('element'))?.target;
  const target = hit.target!;
  return { kind: 'atom', target, label: titleOf(plugin, target, hit.label), ...(atom ? { atom } : {}) };
}

interface Untyped {
  run(id: string, args: object): Promise<StructResult>;
}

/** What Add representation offers, its list's code loaded; none where it does not load (the menu opens without it). */
async function addsOf(host: StageMenuHost, node: Ref, kind: NodeKind): Promise<readonly MenuItem[]> {
  const of = { plugin: host.plugin, run: (id: string, args?: object) => host.run(id, args) };
  try {
    if (kind === 'volume')
      return new (await VolumeRowsCode.load()).VolumeRows(of, new State<LevelUnit>('sigma')).adds(node);
    if (kind === 'particles') return new (await ParticleRowsCode.load()).ParticleRows(of).adds(node);
  } catch {
    // Scene says it, with its Retry
  }
  return [];
}

/** What is under a point of the band's canvas (CSS px from its top-left): a residue, or the sequence. */
export function bandTargetAt(host: StageMenuHost, x: number, y: number): StageMenuTarget {
  const at = host.plugin.models.sequence?.targetAt(x, y);
  return at
    ? { kind: 'atom', target: at.target, label: titleOf(host.plugin, at.target, at.label), band: true }
    : { kind: 'sequence' };
}

/** What the menu key opens with nothing pointed at: the selection's menu, the focused thing's, else `rest`'s. */
export function keyTarget(host: StageMenuHost, rest: 'canvas' | 'sequence'): StageMenuTarget {
  const { selection, focus } = host.plugin.models;
  if (selection?.summary.value.empty === false) return { kind: 'selection' };
  const now = rest === 'canvas' ? focus?.current.value : undefined;
  return now
    ? { kind: 'atom', target: now.target, label: titleOf(host.plugin, now.target, now.label) }
    : { kind: rest };
}
