/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The state tree page's model (viewer › State tree), headless: the rows (the cells flattened by their folds, or by a
// filter), the picked cell, the failed count, the "…" menus, the picked cell's draft (its params, committed by Update)
// and what is being added under a cell (an action's or a transformer's form, committed by Apply). It reads
// `plugin.models.stateTree` and the `state.*` reads; every change is a command run as the person's.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { ContextMenuItem } from '@molstar/ui/components/context-menu/context-menu';
import { flattenTree, keepRows } from '@molstar/ui/components/virtual-list/virtual-list';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import type { StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { StateApplicable, StateNode, StateParams } from '@molstar/struct-plugin/features/state-tree/index';

/** What the model runs commands with: the person's runs (the viewer's `run`: the status line says what they did). */
export interface StateTreeHost {
  readonly plugin: StructPlugin;
  run(id: string, args?: object): Promise<StructResult>;
}

/** One shown row: its cell, level and place among its siblings (its open state is `expanded`'s). */
export interface StateRow {
  readonly ref: string;
  readonly depth: number;
  readonly hasKids: boolean;
  readonly posinset: number;
  readonly setsize: number;
}

const sameRow = (a: StateRow, b: StateRow) =>
  a.depth === b.depth && a.hasKids === b.hasKids && a.posinset === b.posinset && a.setsize === b.setsize;

/** The tree's root as the commands name it: what the toolbar's Add puts things under. */
export const RootRef = 'root';

/** A read of the plugin (no step, nothing said): its value, or undefined when it failed. */
async function read<T>(plugin: StructPlugin, id: string, args: object): Promise<T | undefined> {
  const r = await (plugin.commands as unknown as { run(id: string, a: object): Promise<StructResult<T>> }).run(
    id,
    args,
  );
  return r.ok ? r.value : undefined;
}

/** The top-level params whose values differ (by the definition's equality). */
function differs(def: PD.Params, a: Record<string, unknown>, b: Record<string, unknown>): string[] {
  return Object.keys(def).filter((k) => !PD.isParamEqual(def[k], a[k], b[k]));
}

/**
 * The picked cell's params as a draft (viewer › State tree, the cell's column): edits stay in the form until Update,
 * which runs one `state.update` with the changed params (one step). A change of the cell from elsewhere loads into the
 * form unless the person has edited it (then `stale`); a refused Update keeps the draft (the reason is the status
 * line's).
 */
export class CellDraft {
  readonly form = new State<ParamsFormModel<PD.Params> | undefined>(undefined);
  /** What the cell's params were when last loaded: the draft's changes are against it. */
  readonly #base = new State<Record<string, unknown>>({});
  /** The cell changed elsewhere while the person had edits. */
  readonly stale = new State(false);
  readonly busy = new State(false);
  /** The focus is in the form: what comes from elsewhere waits until it leaves (EC-42). */
  readonly editing = new State(false);
  #definition: PD.Params = {};
  #disposed = false;
  readonly #offs: (() => void)[] = [];

  /** The params that differ from the cell's (top-level names). */
  readonly dirty: ReadonlyState<readonly string[]>;

  constructor(
    private readonly host: StateTreeHost,
    readonly ref: string,
    node: ReadonlyState<StateNode | undefined>,
  ) {
    // the form's values, told here as they move (a form is made once its definition is read)
    const values = new State<Record<string, unknown> | undefined>(undefined);
    let offValues: (() => void) | undefined;
    const offForm = this.form.listen((f) => {
      offValues?.();
      values.set(f ? this.#values(f) : undefined);
      offValues = f?.values.listen((v) => values.set(v as Record<string, unknown>));
    });
    this.#offs.push(offForm, () => offValues?.());
    this.dirty = derive(
      [values, this.#base],
      (v, base) => (v ? differs(this.#definition, v, base) : []),
      (a, b) => a.join() === b.join(),
    );
    void this.#load(true);
    // the cell's node is a new object at each engine write that touched the tree: read again when its version moves
    let last = node.value;
    this.#offs.push(
      // a load held while editing runs once the focus leaves
      this.editing.listen((e) => {
        if (!e) void this.#load(false);
      }),
      node.listen((n) => {
        if (!n || n === last) return;
        last = n;
        void this.#load(false);
      }),
    );
  }

  #values(f: ParamsFormModel<PD.Params>) {
    return f.values.value as Record<string, unknown>;
  }

  async #load(first: boolean) {
    const params = await read<StateParams>(this.host.plugin, 'state.read-params', { ref: this.ref });
    if (this.#disposed || !params?.definition) return;
    const now = params.values;
    if (first || !this.form.value) {
      this.#definition = params.definition;
      this.#base.set(now);
      this.form.set(new ParamsFormModel(params.definition, now as never));
      return;
    }
    const base = this.#base.value;
    if (differs(this.#definition, now, base).length === 0) return;
    if (this.editing.value) return;
    const draft = this.#values(this.form.value);
    if (differs(this.#definition, draft, now).length === 0) {
      // the draft is what the cell now is (this Update's): nothing left to say
      this.#base.set(now);
      this.stale.set(false);
    } else if (differs(this.#definition, draft, base).length === 0) {
      // not edited: follow the cell
      this.#base.set(now);
      this.form.value.load(now as never);
    } else this.stale.set(true);
  }

  /** Whether the cell takes params at all (known once loaded). */
  get hasParams(): boolean {
    return Object.keys(this.#definition).length > 0;
  }

  /** Update: one `state.update` with the changed params; true when it ran (a refusal keeps the draft). */
  async update(): Promise<boolean> {
    const f = this.form.value;
    const changed = this.dirty.value;
    if (!f || !changed.length) return false;
    const values = this.#values(f);
    const params = Object.fromEntries(changed.map((k) => [k, values[k]]));
    this.busy.set(true);
    try {
      const r = await this.host.run('state.update', { ref: this.ref, params });
      if (r.ok) {
        this.#base.set({ ...this.#base.value, ...params });
        this.stale.set(false);
      }
      return r.ok;
    } finally {
      this.busy.set(false);
    }
  }

  /** Reset: the cell's values back in the form. */
  async reset() {
    const params = await read<StateParams>(this.host.plugin, 'state.read-params', { ref: this.ref });
    if (this.#disposed || !params || !this.form.value) return;
    this.#base.set(params.values);
    this.form.value.load(params.values as never);
    this.stale.set(false);
  }

  dispose() {
    this.#disposed = true;
    for (const off of this.#offs) off();
  }
}

/** What is being added under a cell (or the root): an action (v5's) or a transformer, its form, Apply and Cancel. */
export class ApplyDraft {
  readonly form = new State<ParamsFormModel<PD.Params> | undefined>(undefined);
  readonly busy = new State(false);
  #disposed = false;

  constructor(
    private readonly host: StateTreeHost,
    /** The cell it goes under, or `root`. */
    readonly parent: string,
    readonly kind: 'action' | 'transformer',
    readonly item: StateApplicable,
  ) {
    void read<StateParams>(host.plugin, 'state.read-params', { ref: parent, [kind]: item.id }).then((p) => {
      if (!this.#disposed && p?.definition) this.form.set(new ParamsFormModel(p.definition, p.values as never));
    });
  }

  /** Apply: `state.run-action` or `state.apply` with the form's values; the new cell's ref when one was added. */
  async apply(): Promise<StructResult> {
    const params = this.form.value?.values.value ?? {};
    this.busy.set(true);
    try {
      return this.kind === 'action'
        ? await this.host.run('state.run-action', { ref: this.parent, action: this.item.id, params })
        : await this.host.run('state.apply', { parent: this.parent, transformer: this.item.id, params });
    } finally {
      this.busy.set(false);
    }
  }

  dispose() {
    this.#disposed = true;
  }
}

/** The page's state (viewer › State tree): the rows, the filter, the picked cell, its draft, what is being added. */
export class StateTreePageModel {
  /** The filter: a plain text over label, transformer and ref. */
  readonly query = new State('');
  /** The picked cell (its column shows it). */
  readonly picked = new State<string | undefined>(undefined);
  /** The page is narrow: the cell's column is a sheet over the tree (`viewerSpec.stateTree.splitBelowPx`). */
  readonly narrow = new State(false);
  /** Every node, read again at each engine write. */
  readonly nodes: ReadonlyState<readonly StateNode[]>;
  readonly rows: ReadonlyState<readonly StateRow[]>;
  /** The open cells (not folded); while filtering every shown one. */
  readonly expanded: ReadonlyState<ReadonlySet<string>>;
  /** How many cells failed: the toolbar's count. */
  readonly failed: ReadonlyState<number>;
  /** The picked cell's draft, made anew when another is picked. */
  readonly draft: ReadonlyState<CellDraft | undefined>;
  /** What is being added, when the person chose an action or a transformer from a menu. */
  readonly adding = new State<ApplyDraft | undefined>(undefined);
  readonly #draft = new State<CellDraft | undefined>(undefined);
  readonly #offs: (() => void)[] = [];

  constructor(readonly host: StateTreeHost) {
    const model = host.plugin.models.stateTree;
    this.nodes = derive(model.revision, () => model.nodes);
    this.failed = derive(this.nodes, (n) => n.reduce((c, x) => c + (x.failed ? 1 : 0), 0));
    const keep = keepRows<StateRow>((r) => r.ref, sameRow);
    const shownByQuery = derive([this.nodes, this.query], (nodes, query) => matchesOf(nodes, query));
    this.expanded = derive([this.nodes, shownByQuery], (nodes, shown) => {
      const open = new Set<string>();
      for (const n of nodes) if (n.children.length && (shown || !n.collapsed)) open.add(n.ref);
      return open;
    });
    this.rows = derive([this.nodes, shownByQuery, this.expanded], (nodes, shown, open) => {
      const kids = new Map<string | undefined, StateNode[]>();
      for (const n of nodes) {
        if (shown && !shown.has(n.ref)) continue;
        const list = kids.get(n.parent);
        if (list) list.push(n);
        else kids.set(n.parent, [n]);
      }
      const all = new Map<string, number>();
      for (const n of nodes) all.set(n.ref, n.children.length);
      return keep(
        flattenTree(
          kids.get(undefined) ?? [],
          (n) => kids.get(n.ref),
          (n) => open.has(n.ref),
        ).map((f) => ({
          ref: f.node.ref,
          depth: f.depth,
          hasKids: (kids.get(f.node.ref)?.length ?? 0) > 0,
          posinset: f.posinset,
          setsize: f.setsize,
        })),
      );
    });
    this.draft = this.#draft.asReadonly;
    // the picked cell's draft follows the pick; a picked cell that goes is unpicked
    this.#offs.push(
      this.picked.listen((ref) => this.#makeDraft(ref)),
      this.nodes.listen(() => {
        const p = this.picked.value;
        if (p && !model.get(p)) this.picked.set(undefined);
        const a = this.adding.value;
        if (a && a.parent !== RootRef && !model.get(a.parent)) this.cancelAdding();
      }),
    );
  }

  #makeDraft(ref: string | undefined) {
    this.#draft.value?.dispose();
    this.#draft.set(ref ? new CellDraft(this.host, ref, this.node(ref)) : undefined);
  }

  /** A cell's node, following the engine. */
  node(ref: string): ReadonlyState<StateNode | undefined> {
    const model = this.host.plugin.models.stateTree;
    return derive(this.nodes, () => model.get(ref));
  }

  /** Opens the page at a cell: picked, its ancestors unfolded, the filter cleared when it hides it. */
  async openAt(ref: string | undefined) {
    const model = this.host.plugin.models.stateTree;
    if (!ref || !model.get(ref)) return;
    const shown = matchesOf(this.nodes.value, this.query.value);
    if (shown && !shown.has(ref)) this.query.set('');
    for (let p = model.get(ref)?.parent; p; p = model.get(p)?.parent) {
      if (model.get(p)?.collapsed) await this.setOpen(p, true);
    }
    this.cancelAdding();
    this.picked.set(ref);
  }

  pick(ref: string | undefined) {
    if (ref !== undefined) this.cancelAdding();
    this.picked.set(ref);
  }

  /** A fold: the cell's `cell:collapsed` (`state.set-collapsed`, no step). A filter shows every match open. */
  setOpen(ref: string, open: boolean) {
    if (this.query.value.trim()) return Promise.resolve();
    return this.host.run('state.set-collapsed', { ref, collapsed: !open });
  }

  toggleVisible(ref: string) {
    const n = this.host.plugin.models.stateTree.get(ref);
    if (n) return this.host.run('state.set-visibility', { selector: ref, visible: n.hidden });
    return Promise.resolve();
  }

  /** Retry a failed cell: `state.update { force }` (no step). */
  retry(ref: string) {
    return this.host.run('state.update', { ref, params: {}, force: true });
  }

  remove(ref: string) {
    return this.host.run('state.remove', { ref });
  }

  /** Starts adding under a cell (or `root`): the column shows its form. */
  startAdding(parent: string, kind: 'action' | 'transformer', item: StateApplicable) {
    this.adding.value?.dispose();
    this.adding.set(new ApplyDraft(this.host, parent, kind, item));
  }

  cancelAdding() {
    this.adding.value?.dispose();
    this.adding.set(undefined);
  }

  /** Apply what is being added; on success the form closes and the new cell (if one) is picked. */
  async applyAdding(): Promise<boolean> {
    const a = this.adding.value;
    if (!a) return false;
    const r = await a.apply();
    if (!r.ok || this.adding.value !== a) return r.ok;
    this.cancelAdding();
    const ref = (r.value as { ref?: string } | undefined)?.ref;
    if (ref) this.picked.set(ref);
    return true;
  }

  /**
   * The "…" of a cell (or `root`, the toolbar's Add): v5's actions that apply to it, Add (a transformer, by name),
   * Retry when it failed, Remove. Read when it opens.
   */
  async menu(ref: string): Promise<ContextMenuItem[]> {
    const model = this.host.plugin.models.stateTree;
    const node = ref === RootRef ? undefined : model.get(ref);
    if (ref !== RootRef && !node) return [];
    const under = await read<{ actions: StateApplicable[]; transformers: StateApplicable[] }>(
      this.host.plugin,
      'state.applicable',
      { parent: ref },
    );
    const failed = node?.failed ? 'It failed: nothing can be built under it until it builds.' : undefined;
    const choice = (kind: 'action' | 'transformer') => (a: StateApplicable) => ({
      id: `${kind}:${a.id}`,
      label: `${a.name}…`,
      ...(failed ? { disabled: failed } : {}),
      run: () => this.startAdding(ref, kind, a),
    });
    const items: ContextMenuItem[] = (under?.actions ?? []).map(choice('action'));
    if (under?.transformers.length) {
      items.push({
        id: 'add',
        label: 'Add',
        icon: 'plus',
        separated: items.length > 0,
        items: under.transformers.map(choice('transformer')),
        run: () => {},
      });
    }
    if (node?.failed) {
      items.push({ id: 'retry', label: 'Retry', icon: 'refresh-cw', separated: true, run: () => void this.retry(ref) });
    }
    if (node) {
      items.push({
        id: 'remove',
        label: 'Remove',
        icon: 'trash-2',
        separated: !node.failed && items.length > 0,
        run: () => void this.remove(ref),
      });
    }
    return items;
  }

  dispose() {
    for (const off of this.#offs) off();
    this.#draft.value?.dispose();
    this.adding.value?.dispose();
  }
}

/** The cells a filter shows: the matches (label, transformer, ref; ignoring case) and their ancestors; none: all. */
export function matchesOf(nodes: readonly StateNode[], query: string): ReadonlySet<string> | undefined {
  const q = query.trim().toLowerCase();
  if (!q) return undefined;
  const byRef = new Map(nodes.map((n) => [n.ref, n]));
  const shown = new Set<string>();
  for (const n of nodes) {
    if (![n.label, n.transformer, n.ref].some((s) => s.toLowerCase().includes(q))) continue;
    for (let x: StateNode | undefined = n; x && !shown.has(x.ref); x = x.parent ? byRef.get(x.parent) : undefined)
      shown.add(x.ref);
  }
  return shown;
}
