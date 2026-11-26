/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The State tree mock's model (views.md, State tree; features.md F-TREE-1; session.md, the engine's tree is the truth for
// `data`): the engine's cells as fake data, the transformers that made them (their params are the form), and the `state.*`
// and `history.*` stand-in commands the page runs. The fake plugin has no state-tree model: the cells live here (a gap,
// in the notes). Crude on purpose: timers stand in for the engine's reconciler.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { IconName } from '@molstar/ui/components/icon/icon';
import { StatusModel } from '@molstar/ui/status/status-model';
import { type CommandResult, FakeStructPlugin } from '../../support/fake-plugin.js';
import type { RealPlugin } from '../../support/real-plugin.js';

export type CellState = 'ok' | 'pending' | 'error';

/** One cell of the engine's tree (session.md: a cell is one node; its own state is the `cell:` flags). */
export interface Cell {
  /** The engine's ref. */
  ref: string;
  /** The transformer that made it (its namespace is the owner's). */
  transformer: string;
  label: string;
  /** What the engine's object says of itself (its `description`: "1 model", "3,999 elements"); none for most. */
  description?: string;
  parent?: string;
  params: Record<string, unknown>;
  state: CellState;
  error?: { message: string; hint?: string };
  /** `cell:hidden`. */
  hidden: boolean;
  /** `cell:locked`. */
  locked?: boolean;
  /** `cell:ghost`: made by the engine itself, not shown by default views. */
  ghost?: boolean;
}

export interface Transformer {
  title: string;
  icon: IconName;
  params: PD.Params;
  /** The extension that brings it (the namespace of its name). */
  owner?: string;
  /** What can be applied under a cell of it ("Add ..." in its menu). */
  apply?: readonly string[];
}

const typeOptions: ['cartoon' | 'ball-and-stick', string][] = [
  ['cartoon', 'Cartoon'],
  ['ball-and-stick', 'Ball & Stick'],
];

export const transformers: Record<string, Transformer> = {
  'ms-plugin.download': {
    title: 'Download',
    icon: 'download',
    params: {
      url: PD.Text('', { label: 'Url' }),
      isBinary: PD.Boolean(false, { label: 'Binary' }),
    },
    apply: ['ms-plugin.parse-cif'],
  },
  'ms-plugin.parse-cif': {
    title: 'Parse CIF',
    icon: 'file',
    params: {},
    apply: ['ms-plugin.trajectory-from-mmcif'],
  },
  'ms-plugin.trajectory-from-mmcif': {
    title: 'Trajectory from mmCIF',
    icon: 'trajectory',
    params: { blockHeader: PD.Text('', { label: 'Block header' }) },
    apply: ['ms-plugin.model-from-trajectory'],
  },
  'ms-plugin.model-from-trajectory': {
    title: 'Model from trajectory',
    icon: 'structure',
    params: { modelIndex: PD.Numeric(0, { min: 0, max: 30, step: 1 }, { label: 'Model index' }) },
    apply: ['ms-plugin.structure-from-model'],
  },
  'ms-plugin.structure-from-model': {
    title: 'Structure from model',
    icon: 'structure',
    params: {
      type: PD.MappedStatic(
        'assembly',
        {
          assembly: PD.Group({
            id: PD.Select(
              '1',
              [
                ['1', '1'],
                ['2', '2'],
              ],
              { label: 'Id' },
            ),
          }),
          model: PD.Group({}),
        },
        {
          label: 'Type',
          options: [
            ['assembly', 'Assembly'],
            ['model', 'Model'],
          ],
        },
      ),
    },
    apply: ['ms-plugin.structure-component', 'anvil:membrane-orientation'],
  },
  'ms-plugin.structure-component': {
    title: 'Structure component',
    icon: 'box',
    params: {
      kind: PD.Select(
        'polymer',
        [
          ['polymer', 'Polymer'],
          ['ligand', 'Ligand'],
          ['water', 'Water'],
        ],
        { label: 'Kind' },
      ),
      label: PD.Text('', { label: 'Label' }),
      nullIfEmpty: PD.Boolean(true, { label: 'Null if empty' }),
    },
    apply: ['ms-plugin.structure-representation-3d'],
  },
  'ms-plugin.structure-representation-3d': {
    title: 'Structure representation 3D',
    icon: 'cartoon',
    params: {
      type: PD.MappedStatic(
        'cartoon',
        {
          cartoon: PD.Group({
            sizeFactor: PD.Numeric(0.2, { min: 0, max: 1, step: 0.01 }),
            aspectRatio: PD.Numeric(5, { min: 1, max: 10, step: 0.1 }),
            tubularHelices: PD.Boolean(false),
          }),
          'ball-and-stick': PD.Group({
            sizeFactor: PD.Numeric(0.15, { min: 0, max: 1, step: 0.01 }),
            ignoreHydrogens: PD.Boolean(false),
          }),
        },
        { label: 'Type', options: typeOptions },
      ),
      colorTheme: PD.Select(
        'chain-id',
        [
          ['chain-id', 'Chain ID'],
          ['element-symbol', 'Element symbol'],
          ['uniform', 'Uniform'],
        ],
        { label: 'Color theme' },
      ),
      sizeTheme: PD.Select(
        'uniform',
        [
          ['uniform', 'Uniform'],
          ['physical', 'Physical'],
        ],
        { label: 'Size theme' },
      ),
      alpha: PD.Numeric(1, { min: 0, max: 1, step: 0.01 }, { label: 'Alpha' }),
    },
  },
  'anvil:membrane-orientation': {
    title: 'Membrane orientation',
    icon: 'shapes',
    owner: 'ANVIL',
    params: {
      numberOfSpherePoints: PD.Numeric(175, { min: 35, max: 700, step: 1 }, { label: 'Sphere points' }),
      thickness: PD.Numeric(25, { min: 15, max: 40, step: 1 }, { label: 'Thickness' }),
      afMarginOfError: PD.Numeric(0.1, { min: 0, max: 1, step: 0.01 }, { label: 'Margin of error' }),
    },
    apply: ['anvil:membrane-representation'],
  },
  'anvil:membrane-representation': {
    title: 'Membrane representation',
    icon: 'shapes',
    owner: 'ANVIL',
    params: { opacity: PD.Numeric(0.5, { min: 0, max: 1, step: 0.01 }, { label: 'Opacity' }) },
  },
};

/** A transformer the catalog above does not list (the engine has more): its id for a title, no apply list. */
export function transformerOf(id: string): Transformer {
  return transformers[id] ?? { title: id.replace(/^[^.]*\./, ''), icon: 'file', params: {} };
}

/**
 * A cell's form. The mock's own cells have their transformer's params; a real cell has what the plugin reads (`state.get`
 * gives values, never the transformer's definition), so its form is the flat ones: text, numbers, switches, and an
 * asset's `url`. The nested ones (a representation's type and themes) have none here.
 */
export function formOf(c: Cell, real: boolean): PD.Params {
  if (!real) return transformerOf(c.transformer).params;
  const out: PD.Params = {};
  for (const [k, v] of Object.entries(c.params)) {
    if (typeof v === 'string') out[k] = PD.Text(v, { label: k });
    else if (typeof v === 'number') out[k] = PD.Numeric(v, {}, { label: k });
    else if (typeof v === 'boolean') out[k] = PD.Boolean(v, { label: k });
    else if (v && typeof v === 'object' && typeof (v as { url?: unknown }).url === 'string')
      out[k] = PD.Text((v as { url: string }).url, { label: k === 'url' ? 'Url' : k });
  }
  return out;
}

const defaults = (transformer: string) => PD.getDefaultValues(transformers[transformer].params) as Record<string, any>;

export function makeCell(
  ref: string,
  transformer: string,
  label: string,
  parent: string | undefined,
  params: Record<string, unknown> = {},
  extra: Partial<Cell> = {},
): Cell {
  return {
    ref,
    transformer,
    label,
    parent,
    params: { ...defaults(transformer), ...params },
    state: 'ok',
    hidden: false,
    ...extra,
  };
}

/** The cells one loaded entry makes (the engine's chain: Download → Parse → Trajectory → Model → Structure → components). */
export function entryCells(id: string, extra: { ext?: boolean; ghost?: boolean } = {}): Cell[] {
  const p = id.toLowerCase();
  const cells: Cell[] = [
    makeCell(`${p}-dl`, 'ms-plugin.download', `${id}.cif`, undefined, {
      url: `https://files.rcsb.org/download/${id}.cif`,
    }),
    makeCell(`${p}-cif`, 'ms-plugin.parse-cif', 'CIF File', `${p}-dl`, {}, { description: '1 block' }),
    makeCell(`${p}-traj`, 'ms-plugin.trajectory-from-mmcif', 'Trajectory', `${p}-cif`, {}, { description: '1 model' }),
    makeCell(
      `${p}-model`,
      'ms-plugin.model-from-trajectory',
      'Model 1',
      `${p}-traj`,
      {},
      { description: '1,186 atoms' },
    ),
    makeCell(
      `${p}-struct`,
      'ms-plugin.structure-from-model',
      'Assembly 1',
      `${p}-model`,
      {
        type: { name: 'assembly', params: { id: '1' } },
      },
      { description: '1,186 elements' },
    ),
    makeCell(
      `${p}-poly`,
      'ms-plugin.structure-component',
      'Polymer',
      `${p}-struct`,
      {
        kind: 'polymer',
        label: 'Polymer',
      },
      { description: '1,096 elements' },
    ),
    makeCell(`${p}-cartoon`, 'ms-plugin.structure-representation-3d', 'Cartoon', `${p}-poly`),
    makeCell(
      `${p}-lig`,
      'ms-plugin.structure-component',
      'Ligand',
      `${p}-struct`,
      { kind: 'ligand', label: 'Ligand' },
      { description: '20 elements' },
    ),
    makeCell(`${p}-bns`, 'ms-plugin.structure-representation-3d', 'Ball & Stick', `${p}-lig`, {
      type: { name: 'ball-and-stick', params: { sizeFactor: 0.15, ignoreHydrogens: false } },
      colorTheme: 'element-symbol',
    }),
  ];
  if (extra.ext) {
    cells.push(
      makeCell(`${p}-anvil`, 'anvil:membrane-orientation', 'Membrane orientation', `${p}-struct`, {
        thickness: 28,
      }),
      makeCell(`${p}-anvil-repr`, 'anvil:membrane-representation', 'Membrane planes', `${p}-anvil`),
    );
  }
  if (extra.ghost) {
    cells.push(
      makeCell(
        `${p}-focus`,
        'ms-plugin.structure-component',
        'Focus surroundings',
        `${p}-struct`,
        { kind: 'polymer', label: 'Focus' },
        { ghost: true, locked: true },
      ),
      makeCell(
        `${p}-focus-bns`,
        'ms-plugin.structure-representation-3d',
        'Ball & Stick',
        `${p}-focus`,
        {
          type: { name: 'ball-and-stick', params: { sizeFactor: 0.15, ignoreHydrogens: false } },
        },
        { ghost: true, locked: true },
      ),
    );
  }
  return cells;
}

/** The entry whose download failed: nothing was built under it. */
export function failedEntry(): Cell[] {
  return [
    makeCell(
      'af-dl',
      'ms-plugin.download',
      'AF-P12345.cif',
      undefined,
      {
        url: 'https://alphafold.ebi.ac.uk/files/AF-P12345-F1-model_v4.cif',
      },
      {
        state: 'error',
        error: {
          message: 'Could not fetch https://alphafold.ebi.ac.uk/files/AF-P12345-F1-model_v4.cif: 404 Not Found.',
          hint: 'Check the address, or open the entry by its id from Home.',
        },
      },
    ),
  ];
}

const ids = ['1CBS', '4HHB', '3J3Q', '6XR8', '7K00', '2HHB', '1TUP', '5XNL', '8GLV', '1AON'];
/** A long tree: many entries, all closed but the first. */
export function longTree(entries: number): Cell[] {
  const out: Cell[] = [];
  for (let i = 0; i < entries; i++) {
    const id =
      i < ids.length
        ? ids[i]
        : `${1 + (i % 9)}${String.fromCharCode(65 + (i % 26))}${String.fromCharCode(65 + ((i * 7) % 26))}${i % 10}`;
    out.push(...entryCells(id, { ext: i % 7 === 0 }));
  }
  return out;
}

export const kindWord = (c: Cell) => transformers[c.transformer]?.title ?? c.transformer;

interface Step {
  label: string;
  cells: readonly Cell[];
}

/** What the page shares: the cells, the view state, the stand-in plugin with its `state.*` and `history.*` commands. */
export class StateTreeCtx {
  readonly plugin = new FakeStructPlugin({ scene: [] });
  readonly status = new StatusModel();
  readonly #cells: State<readonly Cell[]>;
  readonly cells: ReadonlyState<readonly Cell[]>;
  readonly picked = new State<string | undefined>(undefined);
  readonly expanded: State<ReadonlySet<string>>;
  readonly query = new State('');
  /** A mock control: the network. Down, a retry fails again. */
  readonly networkUp = new State(false);
  readonly #past = new State<readonly Step[]>([]);
  readonly #future = new State<readonly Step[]>([]);
  readonly undoLabel: ReadonlyState<string | undefined>;
  readonly redoLabel: ReadonlyState<string | undefined>;
  readonly #byRef = new Map<string, ReadonlyState<Cell | undefined>>();
  #timers = new Set<ReturnType<typeof setTimeout>>();
  #serial = 0;

  /** The real plugin, when the page shows its tree (the mock's cells are then none). */
  readonly real: RealPlugin | undefined;
  /** What `state.get` read of each cell: its params. */
  readonly #read = new Map<string, Record<string, unknown>>();
  #unlisten: (() => void) | undefined;

  constructor(cells: readonly Cell[], options: { picked?: string; open?: readonly string[]; real?: RealPlugin } = {}) {
    this.real = options.real;
    this.#cells = new State(cells);
    this.cells = this.#cells;
    const history = options.real?.plugin.models.history;
    this.undoLabel = history
      ? derive(history.steps, (st) => st[st.length - 1]?.label)
      : derive(this.#past, (p) => p[p.length - 1]?.label);
    this.redoLabel = history
      ? derive(history.redoable, (st) => st[st.length - 1]?.label)
      : derive(this.#future, (f) => f[f.length - 1]?.label);
    if (this.real) {
      const model = this.real.plugin.models.stateTree;
      this.#unlisten = model.revision.listen(() => this.#syncReal());
      this.#syncReal();
      this.expanded = new State<ReadonlySet<string>>(new Set(options.open ?? []));
      // picked once its params are read (the form is made from them)
      if (options.picked) void this.pick(options.picked);
      return;
    }
    this.expanded = new State<ReadonlySet<string>>(
      new Set(options.open ?? cells.filter((c) => !c.parent).map((c) => c.ref)),
    );
    this.picked.set(options.picked);
    this.#register();
    // A cell that failed is the tree's lasting state (its row's mark, its error in its column); its message is posted
    // once, when it happens (here: as the story opens), with Retry and Show (visual-language.md B9).
    for (const c of cells) {
      if (c.state !== 'error' || !c.error) continue;
      this.status.post(c.error.message, 'error', {
        detail: c.error.hint,
        actions: [
          { label: 'Retry', run: () => void this.run('state.run-action', { node: c.ref, action: 'retry' }) },
          { label: 'Show', run: () => this.picked.set(c.ref) },
        ],
      });
    }
  }

  dispose() {
    this.#unlisten?.();
    for (const t of this.#timers) clearTimeout(t);
    this.#timers.clear();
  }

  cell(ref: string): ReadonlyState<Cell | undefined> {
    let s = this.#byRef.get(ref);
    if (!s) {
      s = derive(this.#cells, (cells) => cells.find((c) => c.ref === ref));
      this.#byRef.set(ref, s);
    }
    return s;
  }

  /**
   * Runs a command. One that ran and failed (not a check on what was typed, `invalid`) is posted to the stage's status
   * line with its hint, Retry, and Show for its cell (visual-language.md B9); never under the form.
   */
  run(id: string, args: unknown = {}): CommandResult {
    if (this.real) return this.#runReal(this.real, id, args);
    const r = this.plugin.commands.run(id, args);
    if (!r.ok && r.class !== 'invalid' && r.class !== 'aborted') {
      const node = (args as { node?: string }).node;
      this.status.post(r.message, 'error', {
        detail: r.hint,
        actions: [
          { label: 'Retry', run: () => void this.run(id, args) },
          ...(node && this.cell(node).value ? [{ label: 'Show', run: () => this.picked.set(node) }] : []),
        ],
      });
    }
    return r;
  }

  /** The rows of `plugin.models.stateTree` as cells, with the params `state.get` read. */
  #syncReal() {
    const real = this.real!;
    const nodes = real.plugin.models.stateTree.nodes;
    this.#cells.set(
      nodes.map((n) => ({
        ref: n.ref,
        transformer: n.transformer,
        label: n.label,
        parent: n.parent,
        params: this.#read.get(n.ref) ?? {},
        state: n.status,
        ...(n.error ? { error: { message: n.error } } : {}),
        hidden: n.hidden,
        ghost: n.ghost,
      })),
    );
  }

  /** Reads a cell's params (`state.get`), then shows it picked: its form needs them. */
  async pick(ref: string) {
    if (!this.real) {
      this.run('state.get', { node: ref });
      this.picked.set(ref);
      return;
    }
    await this.#hydrate(this.real, ref);
    this.picked.set(ref);
  }

  async #hydrate(real: RealPlugin, ref: string) {
    const got = await real.surface.commands.run('state.get', { ref });
    if (!got.ok) return;
    this.#read.set(ref, (got.value as { params?: Record<string, unknown> }).params ?? {});
    this.#syncReal();
  }

  /** The mock's command ids as the plugin has them (`node` is `ref`; a retry is a forced update, no action). */
  #runReal(real: RealPlugin, id: string, args: unknown): CommandResult {
    const a = args as Record<string, any>;
    let cmd = id;
    let body: Record<string, unknown> = {};
    let said: string | undefined;
    if (id === 'state.get') {
      void this.pick(a.node);
      return { ok: true, changed: false };
    } else if (id === 'state.update') {
      // an asset's `url` is text in the form and `{ url, name }` in the cell
      const was = this.#read.get(a.node) ?? {};
      const params = Object.fromEntries(
        Object.entries(a.params as Record<string, unknown>).map(([k, v]) => {
          const old = was[k];
          return [k, old && typeof old === 'object' && typeof v === 'string' ? { ...old, url: v } : v];
        }),
      );
      body = { ref: a.node, params };
      said = `Updated ${this.cell(a.node).value?.label ?? ''}`;
    } else if (id === 'state.apply') {
      body = { parent: a.parent, transformer: a.transformer };
      said = `Added ${transformerOf(a.transformer).title}`;
    } else if (id === 'state.run-action') {
      cmd = 'state.update';
      body = { ref: a.node, params: {}, force: true };
    } else if (id === 'state.remove') {
      body = { ref: a.node };
      said = `Removed ${this.cell(a.node).value?.label ?? ''}`;
    } else if (id === 'state.set-visibility') {
      body = { selector: `#${a.node}`, visible: a.visible };
    } else if (id !== 'history.undo' && id !== 'history.redo') {
      return { ok: false, class: 'not-found', message: `No command '${id}'.` };
    }
    void real.surface.commands.run(cmd, body).then(async (r) => {
      await real.plugin.settle();
      if (!r.ok) {
        // a run that failed is the status line's, with Retry (B9); a typed value the plugin refused is `invalid`
        if (r.code !== 'invalid')
          this.status.post(r.message, 'error', {
            actions: [{ label: 'Retry', run: () => void this.run(id, args) }],
          });
        return;
      }
      if (said) this.status.post(said, 'success');
      if (id === 'state.remove' && this.picked.value === a.node) this.picked.set(undefined);
      const open = this.picked.value;
      if (open && real.plugin.models.stateTree.get(open)) await this.#hydrate(real, open);
    });
    return { ok: true, changed: true };
  }

  /** Opens or closes a cell's children. */
  setOpen(ref: string, open: boolean) {
    const next = new Set(this.expanded.value);
    if (open) next.add(ref);
    else next.delete(ref);
    this.expanded.set(next);
  }

  /** The engine changes a cell by itself, outside any command (the focus, streaming, a manager): F-HIST-5 territory. */
  outsideEdit(ref: string): boolean {
    const c = this.#cells.value.find((x) => x.ref === ref);
    if (!c || !(c.transformer === 'ms-plugin.structure-representation-3d')) return false;
    this.#write(ref, { params: { ...c.params, alpha: c.params.alpha === 0.6 ? 1 : 0.6 } });
    this.status.post(`${c.label} was changed by the engine`, 'info');
    return true;
  }

  #write(ref: string, patch: Partial<Cell>) {
    this.#cells.set(this.#cells.value.map((c) => (c.ref === ref ? { ...c, ...patch } : c)));
  }

  descendants(ref: string, cells: readonly Cell[] = this.#cells.value): Set<string> {
    const out = new Set<string>();
    let grew = true;
    while (grew) {
      grew = false;
      for (const c of cells) {
        if (c.parent && (c.parent === ref || out.has(c.parent)) && !out.has(c.ref)) {
          out.add(c.ref);
          grew = true;
        }
      }
    }
    return out;
  }

  #commit(label: string, next: readonly Cell[]) {
    this.#past.set([...this.#past.value, { label, cells: this.#cells.value }]);
    this.#future.set([]);
    this.#cells.set(next);
  }

  /** The cell and what is built from it run again: they show as updating, then ready. */
  #recompute(ref: string, ms = 650) {
    const refs = new Set([ref, ...this.descendants(ref)]);
    this.#cells.set(
      this.#cells.value.map((c) => (refs.has(c.ref) && c.state === 'ok' ? { ...c, state: 'pending' } : c)),
    );
    const t = setTimeout(() => {
      this.#timers.delete(t);
      this.#cells.set(
        this.#cells.value.map((c) => (refs.has(c.ref) && c.state === 'pending' ? { ...c, state: 'ok' } : c)),
      );
    }, ms);
    this.#timers.add(t);
  }

  #register() {
    const p = this.plugin;
    const notFound = (ref: string): CommandResult => ({ ok: false, class: 'not-found', message: `No cell '${ref}'.` });
    const find = (ref: string) => this.#cells.value.find((c) => c.ref === ref);
    p.register('state.get', (a: { node: string }) => {
      const c = find(a.node);
      return c ? { ok: true, changed: false, value: c } : notFound(a.node);
    });
    p.register('state.update', (a: { node: string; params: Record<string, unknown> }) => {
      const c = find(a.node);
      if (!c) return notFound(a.node);
      if (c.locked)
        return {
          ok: false,
          class: 'blocked',
          message: `'${c.label}' is locked.`,
          hint: 'The engine keeps a locked cell as it made it.',
        };
      const url = a.params.url;
      if (typeof url === 'string' && !/^https?:\/\/\S+$/.test(url)) {
        // A failed update restores its checkpoint (F-HIST-1): the cell keeps its values, no step.
        return {
          ok: false,
          class: 'failed',
          message: `Cannot fetch '${url}'.`,
          hint: 'Use a full address starting with https://.',
        };
      }
      const changed = Object.keys(a.params).some(
        (k) => !PD.isParamEqual(transformers[c.transformer].params[k], a.params[k], c.params[k]),
      );
      if (!changed) return { ok: true, changed: false };
      this.#commit(
        `Update ${c.label}`,
        this.#cells.value.map((x) => (x.ref === c.ref ? { ...x, params: { ...x.params, ...a.params } } : x)),
      );
      this.#recompute(c.ref);
      this.status.post(`Updated ${c.label}`, 'success');
      return { ok: true, changed: true };
    });
    p.register('state.apply', (a: { parent: string; transformer: string }) => {
      const parent = find(a.parent);
      if (!parent) return notFound(a.parent);
      const t = transformers[a.transformer];
      if (!t) return { ok: false, class: 'not-found', message: `No transformer '${a.transformer}'.` };
      const ref = `${a.transformer.replace(/[^a-z0-9]+/gi, '-')}-${++this.#serial}`;
      const cell = makeCell(ref, a.transformer, t.title, parent.ref, {}, { state: 'pending' });
      const sub = this.descendants(parent.ref);
      const at = this.#cells.value.reduce((last, c, i) => (c.ref === parent.ref || sub.has(c.ref) ? i : last), -1);
      const next = [...this.#cells.value.slice(0, at + 1), cell, ...this.#cells.value.slice(at + 1)];
      this.#commit(`Add ${t.title}`, next);
      this.setOpen(parent.ref, true);
      this.picked.set(ref);
      this.#recompute(ref, 500);
      this.status.post(`Added ${t.title} under ${parent.label}`, 'success');
      return { ok: true, changed: true, value: ref };
    });
    p.register('state.run-action', (a: { node: string; action: string }) => {
      const c = find(a.node);
      if (!c) return notFound(a.node);
      if (a.action !== 'retry')
        return { ok: false, class: 'not-found', message: `No action '${a.action}' for '${c.label}'.` };
      if (c.state !== 'error') return { ok: false, class: 'blocked', message: `'${c.label}' has not failed.` };
      if (!this.networkUp.value) {
        const error = {
          ...c.error!,
          message: `${c.error!.message.replace(/ \(attempt \d+\)$/, '')} (attempt ${(Number(/attempt (\d+)/.exec(c.error!.message)?.[1]) || 1) + 1})`,
        };
        this.#write(c.ref, { error });
        return { ok: false, class: 'failed', message: error.message, hint: c.error!.hint };
      }
      this.#write(c.ref, { state: 'pending', error: undefined });
      this.#recompute(c.ref, 700);
      this.status.post(`${c.label} loaded`, 'success');
      return { ok: true, changed: true };
    });
    p.register('state.remove', (a: { node: string }) => {
      const c = find(a.node);
      if (!c) return notFound(a.node);
      const gone = new Set([c.ref, ...this.descendants(c.ref)]);
      const locked = this.#cells.value.find((x) => gone.has(x.ref) && x.locked);
      if (locked)
        return {
          ok: false,
          class: 'blocked',
          message: `'${locked.label}' is locked.`,
          hint: 'The engine keeps a locked cell, and what it is built from.',
        };
      this.#commit(
        `Remove ${c.label}`,
        this.#cells.value.filter((x) => !gone.has(x.ref)),
      );
      if (this.picked.value && gone.has(this.picked.value)) this.picked.set(undefined);
      this.status.post(
        gone.size === 1 ? `Removed ${c.label}` : `Removed ${c.label} and ${gone.size - 1} below`,
        'info',
      );
      return { ok: true, changed: true };
    });
    p.register('state.set-visibility', (a: { node: string; visible: boolean }) => {
      const c = find(a.node);
      if (!c) return notFound(a.node);
      if (c.hidden === !a.visible) return { ok: true, changed: false };
      this.#commit(
        `${a.visible ? 'Show' : 'Hide'} ${c.label}`,
        this.#cells.value.map((x) => (x.ref === c.ref ? { ...x, hidden: !a.visible } : x)),
      );
      return { ok: true, changed: true };
    });
    p.register('history.undo', () => {
      const past = this.#past.value;
      const step = past[past.length - 1];
      if (!step) return { ok: false, class: 'unavailable', message: 'Nothing to undo.' };
      this.#future.set([...this.#future.value, { label: step.label, cells: this.#cells.value }]);
      this.#past.set(past.slice(0, -1));
      this.#cells.set(step.cells);
      this.status.post(`Undid: ${step.label}`, 'info');
      return { ok: true, changed: true };
    });
    p.register('history.redo', () => {
      const future = this.#future.value;
      const step = future[future.length - 1];
      if (!step) return { ok: false, class: 'unavailable', message: 'Nothing to redo.' };
      this.#past.set([...this.#past.value, { label: step.label, cells: this.#cells.value }]);
      this.#future.set(future.slice(0, -1));
      this.#cells.set(step.cells);
      this.status.post(`Redid: ${step.label}`, 'info');
      return { ok: true, changed: true };
    });
  }
}
