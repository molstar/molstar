/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A stand-in for the Struct* plugin, for the design mocks only: the public surface the drafts describe (models as
// read-only reactive states, commands run by id with typed results), backed by fake data. No engine, no canvas. A mock
// that needs something this surface does not give has found a gap in the design: say so in the mock's notes, never
// reach around it.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';

// --- Addressing (selection: one serializable target) ---

export type Address =
  | { all: true }
  | { keyword: string }
  | { address: string; numbering?: 'auth' | 'label' }
  | { query: string; language: string }
  | { node: string }
  | { combine: 'union' | 'intersect' | 'subtract'; of: readonly Address[] }
  | { around: Address; radius: number; wholeResidues?: boolean };

export interface Target {
  structures?: 'current' | readonly string[];
  select: Address;
}

// --- The scene (scene model: nodes keyed by ref) ---

export type NodeKind =
  | 'structure'
  | 'trajectory'
  | 'group'
  | 'component'
  | 'representation'
  | 'measurement'
  | 'volume'
  | `ext:${string}`;

export interface SceneNode {
  id: string;
  kind: NodeKind;
  parent?: string;
  label: string;
  /** One line of facts under the label ("3,624 atoms · 2 chains", "Cartoon · Chain ID"). */
  facts?: string;
  tags: readonly string[];
  visible: boolean;
  state: 'ok' | 'pending' | 'error';
  /** A lazy group's children are made on first expand. */
  lazy?: { count: number };
  /** A representation's type and theme, for the inspector. */
  repr?: { type: string; theme: string; params: Record<string, unknown> };
  /** A component's target. */
  target?: Target;
}

// --- Selection (live: view state; history; named) ---

export interface SelectionSummary {
  /** In Mol* words: "8 residues", "REA 200 | A". */
  label: string;
  /** One line per structure: the structure's label and its count. */
  perStructure: readonly { structure: string; label: string; count: number }[];
  empty: boolean;
}

// --- Commands: run by id, a typed result, never a throw (commands, reporting) ---

export type ResultClass =
  | 'invalid'
  | 'blocked'
  | 'unavailable'
  | 'not-found'
  | 'ambiguous'
  | 'confirm'
  | 'aborted'
  | 'failed';

export type CommandResult<T = unknown> =
  | { ok: true; changed: boolean; value?: T }
  | { ok: false; class: ResultClass; message: string; hint?: string; detail?: { code: string } };

export interface CommandRun {
  id: string;
  args: unknown;
  result: CommandResult;
  at: number;
  /** The run's number in the plugin's life: two runs of one command in one millisecond are two. */
  seq: number;
}

type Handler = (args: any) => CommandResult;

export interface FakePluginOptions {
  scene?: readonly SceneNode[];
}

/** The stand-in: `models` and `commands`, the only surface a custom UI (and a mock) may use. */
export class FakeStructPlugin {
  readonly #scene: State<readonly SceneNode[]>;
  readonly #selection = new State<SelectionSummary>(emptySelection);
  readonly #selectionHistory = new State<readonly SelectionSummary[]>([]);
  readonly #focus = new State<Target | undefined>(undefined);
  readonly #hover = new State<{ surface: string; label: string; target?: Target } | undefined>(undefined);
  readonly #picked = new State<string | undefined>(undefined);
  readonly #runs = new State<readonly CommandRun[]>([]);
  #seq = 0;
  readonly #handlers = new Map<string, Handler>();

  readonly models: {
    scene: ReadonlyState<readonly SceneNode[]>;
    selection: ReadonlyState<SelectionSummary> & { history: ReadonlyState<readonly SelectionSummary[]> };
    focus: ReadonlyState<Target | undefined>;
    hover: ReadonlyState<{ surface: string; label: string; target?: Target } | undefined>;
    /** The tree's picked row: in the real viewer the Scene view's own state (`SceneTreeModel.picked`), no model. */
    picked: ReadonlyState<string | undefined>;
    /** Every run, newest last: what a mock shows in its "ran" strip. */
    runs: ReadonlyState<readonly CommandRun[]>;
  };

  readonly commands = {
    run: <T = unknown>(id: string, args: unknown = {}): CommandResult<T> => this.#run(id, args) as CommandResult<T>,
    has: (id: string) => this.#handlers.has(id),
  };

  constructor(options: FakePluginOptions = {}) {
    this.#scene = new State(options.scene ?? oneStructureScene());
    this.models = {
      scene: this.#scene,
      selection: Object.assign(this.#selection, { history: this.#selectionHistory }) as never,
      focus: this.#focus,
      hover: this.#hover,
      picked: this.#picked,
      runs: this.#runs,
    };
    this.#registerBuiltIns();
  }

  /** The children of a node, in order (a derived state per call: fine for mocks). */
  children(id: string | undefined): ReadonlyState<readonly SceneNode[]> {
    return derive(this.#scene, (nodes) => nodes.filter((n) => n.parent === id));
  }

  node(id: string): SceneNode | undefined {
    return this.#scene.value.find((n) => n.id === id);
  }

  /** A mock's own command (a stand-in for a feature's or an extension's). */
  register(id: string, handler: Handler) {
    this.#handlers.set(id, handler);
  }

  #run(id: string, args: unknown): CommandResult {
    const handler = this.#handlers.get(id);
    const result: CommandResult = handler
      ? handler(args)
      : { ok: false, class: 'not-found', message: `No command '${id}'.`, detail: { code: 'struct.command.unknown' } };
    this.#runs.set([...this.#runs.value.slice(-19), { id, args, result, at: Date.now(), seq: ++this.#seq }]);
    return result;
  }

  #update(id: string, patch: Partial<SceneNode>) {
    this.#scene.set(this.#scene.value.map((n) => (n.id === id ? { ...n, ...patch } : n)));
  }

  #registerBuiltIns() {
    const ok = (changed = true): CommandResult => ({ ok: true, changed });
    this.register('scene.set-visibility', (a: { node: string; visible: boolean }) => {
      if (!this.node(a.node)) return { ok: false, class: 'not-found', message: `No node '${a.node}'.` };
      this.#update(a.node, { visible: a.visible });
      return ok();
    });
    // the tree's picked row, the view's state in the real viewer (no command): the mocks run the fake's
    // `scene.inspect { node }` or its old `scene.pick { node }`
    const pick = (a: { node?: string | null }) => {
      this.#picked.set(a.node ?? undefined);
      return ok();
    };
    this.register('scene.inspect', pick);
    this.register('scene.pick', pick);
    this.register('representation.update', (a: { node: string; params: Record<string, unknown> }) => {
      const n = this.node(a.node);
      if (!n?.repr) return { ok: false, class: 'not-found', message: `No representation '${a.node}'.` };
      this.#update(a.node, { repr: { ...n.repr, params: { ...n.repr.params, ...a.params } } });
      return ok();
    });
    this.register('representation.set', (a: { node: string; type: string }) => {
      const n = this.node(a.node);
      if (!n?.repr) return { ok: false, class: 'not-found', message: `No representation '${a.node}'.` };
      // A type change keeps what carries over (opacity, theme) and starts the rest from the new type's defaults.
      const opacity = n.repr.params.opacity;
      this.#update(a.node, {
        repr: { type: a.type, theme: n.repr.theme, params: opacity === undefined ? {} : { opacity } },
        facts: `${typeLabel(a.type)} · ${themeLabel(n.repr.theme)}`,
      });
      return ok();
    });
    this.register('representation.color-by', (a: { node: string; theme: string }) => {
      const n = this.node(a.node);
      if (!n?.repr) return { ok: false, class: 'not-found', message: `No representation '${a.node}'.` };
      this.#update(a.node, {
        repr: { ...n.repr, theme: a.theme },
        facts: `${typeLabel(n.repr.type)} · ${themeLabel(a.theme)}`,
      });
      return ok();
    });
    this.register('selection.set', (a: { summary: SelectionSummary }) => {
      this.#pushHistory();
      this.#selection.set(a.summary);
      return ok();
    });
    this.register('selection.clear', () => {
      if (this.#selection.value.empty) return ok(false);
      this.#pushHistory();
      this.#selection.set(emptySelection);
      return ok();
    });
    this.register('selection.previous', () => {
      const h = this.#selectionHistory.value;
      if (!h.length) return { ok: false, class: 'unavailable', message: 'No earlier selection.' };
      this.#selection.set(h[h.length - 1]);
      this.#selectionHistory.set(h.slice(0, -1));
      return ok();
    });
    this.register('focus.set', (a: { target?: Target }) => {
      this.#focus.set(a.target);
      return ok();
    });
    this.register('hover.set', (a: { surface: string; label: string; target?: Target } | undefined) => {
      this.#hover.set(a);
      return ok();
    });
  }

  #pushHistory() {
    const current = this.#selection.value;
    if (current.empty) return;
    // Bounded (`config.selection.historySize`, 10).
    this.#selectionHistory.set([...this.#selectionHistory.value.slice(-9), current]);
  }
}

export const emptySelection: SelectionSummary = { label: 'Nothing selected', perStructure: [], empty: true };

const typeLabels: Record<string, string> = {
  cartoon: 'Cartoon',
  'ball-and-stick': 'Ball & stick',
  spacefill: 'Spacefill',
  'molecular-surface': 'Surface',
  'gaussian-surface': 'Gaussian surface',
  putty: 'Putty',
  line: 'Line',
};
const themeLabels: Record<string, string> = {
  'chain-id': 'Chain ID',
  'element-symbol': 'Element',
  'secondary-structure': 'Secondary structure',
  uniform: 'Uniform',
  'residue-name': 'Residue name',
  'entity-id': 'Entity',
  'ext:pae': 'PAE',
  'ext:plddt-confidence': 'Confidence',
};
export const typeLabel = (t: string) => typeLabels[t] ?? t;
export const themeLabel = (t: string) => themeLabels[t] ?? t;

// --- Scenes the mocks share ---

const node = (n: Partial<SceneNode> & Pick<SceneNode, 'id' | 'kind' | 'label'>): SceneNode => ({
  tags: [],
  visible: true,
  state: 'ok',
  ...n,
});

const repr = (id: string, parent: string, type: string, theme: string, params: Record<string, unknown> = {}) =>
  node({
    id,
    kind: 'representation',
    parent,
    label: typeLabel(type),
    facts: `${typeLabel(type)} · ${themeLabel(theme)}`,
    repr: { type, theme, params },
  });

/** One structure: 1CBS with a polymer and a ligand, the auto preset's result. */
export function oneStructureScene(): SceneNode[] {
  return [
    node({ id: 's1', kind: 'structure', label: '1CBS', facts: '3,624 atoms · 2 chains · Assembly 1' }),
    node({ id: 's1-entities', kind: 'group', parent: 's1', label: 'Entities', lazy: { count: 3 } }),
    node({ id: 's1-components', kind: 'group', parent: 's1', label: 'Components' }),
    node({
      id: 's1-polymer',
      kind: 'component',
      parent: 's1-components',
      label: 'Polymer',
      tags: ['preset:auto'],
      target: { select: { keyword: 'polymer' } },
    }),
    repr('s1-polymer-cartoon', 's1-polymer', 'cartoon', 'chain-id', { opacity: 1, quality: 'auto', sizeFactor: 0.2 }),
    node({
      id: 's1-ligand',
      kind: 'component',
      parent: 's1-components',
      label: 'Ligand REA',
      tags: ['preset:auto'],
      target: { select: { keyword: 'ligand' } },
    }),
    repr('s1-ligand-bs', 's1-ligand', 'ball-and-stick', 'element-symbol', { opacity: 1, sizeFactor: 0.15 }),
    node({ id: 's1-other', kind: 'group', parent: 's1', label: 'Other' }),
    node({ id: 'm1', kind: 'measurement', label: 'Measurements', facts: '2 distances' }),
  ];
}

/** Two structures with the same name, and a long one: collisions and cut-off labels. */
export function sameNamesScene(): SceneNode[] {
  return [
    ...oneStructureScene(),
    node({ id: 's2', kind: 'structure', label: '1CBS (2)', facts: '3,624 atoms · Assembly 1 · model 1' }),
    node({ id: 's2-components', kind: 'group', parent: 's2', label: 'Components' }),
    node({
      id: 's3',
      kind: 'structure',
      label: 'Cellular retinoic acid-binding protein type II in complex with all-trans retinoic acid',
      facts: '2,410 atoms · 1 chain',
    }),
  ];
}

/** A mesoscale structure: thousands of chains, lazy groups, Show all. */
export function mesoscaleScene(): SceneNode[] {
  const nodes: SceneNode[] = [
    node({ id: 'h1', kind: 'structure', label: 'HIV capsid', facts: '41 entities · 2,086 chains · 2.4 M atoms' }),
    node({ id: 'h1-entities', kind: 'group', parent: 'h1', label: 'Entities', lazy: { count: 41 } }),
    node({ id: 'h1-components', kind: 'group', parent: 'h1', label: 'Components' }),
  ];
  for (let i = 0; i < 41; i++) {
    nodes.push(
      node({
        id: `h1-e${i}`,
        kind: 'component',
        parent: 'h1-entities',
        label: i === 0 ? 'capsid protein' : `entity ${i + 1}`,
        facts: `${Math.round(1152 / (i + 1))} chains`,
      }),
    );
  }
  return nodes;
}
