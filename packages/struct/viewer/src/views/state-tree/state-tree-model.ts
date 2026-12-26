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
import type { OwnAction } from '@molstar/ui/components/action/action';
import { Pending } from '@molstar/ui/components/button/pending';
import type { EditRunOptions } from '../run-options.js';
import type { TxSpec } from '@molstar/ui/commands/transactions';
import type { MenuItem } from '@molstar/ui/components/context-menu/context-menu';
import { flattenTree, keepRows } from '@molstar/ui/components/virtual-list/virtual-list';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import type { ParamsEditors } from '@molstar/ui/forms/params/params-editors';
import type { Reveal } from '../reveal-row.js';
import type { StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { StateApplicable, StateNode, StateParams } from '@molstar/struct-plugin/default';

/** What the model runs commands with: the person's runs (the viewer's `run`: the status line says what they did). */
export interface StateTreeHost {
  readonly plugin: StructPlugin;
  run(id: string, args?: object, options?: EditRunOptions): Promise<StructResult>;
  /** The viewer's editor registry (viewer › Places, Editor): the cell's form draws its params with it. */
  readonly editors?: ParamsEditors;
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

/** The tree's root as the commands name it (never a row: it is filled from Home). */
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
  #reads = 0;
  readonly #offs: (() => void)[] = [];
  #unfollow?: () => void;

  /** The params that differ from the cell's (top-level names). */
  readonly dirty: ReadonlyState<readonly string[]>;

  constructor(
    private readonly host: StateTreeHost,
    readonly ref: string,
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
    this.#offs.push(
      // a load held while editing runs once the focus leaves
      this.editing.listen((e) => {
        if (!e) void this.#load(false);
      }),
    );
  }

  /** Follows its cell (read again at each engine write), what changed meanwhile read first; `undefined`: no more. */
  follow(node: ReadonlyState<StateNode | undefined> | undefined) {
    this.#unfollow?.();
    // the cell's node is a new object at each engine write that touched the tree
    this.#unfollow = node?.listen((n) => {
      if (n) void this.#load(false);
    });
    if (node && this.form.value) void this.#load(false);
  }

  #values(f: ParamsFormModel<PD.Params>) {
    return f.values.value as Record<string, unknown>;
  }

  /** The cell's params read anew; only the latest read lands (an earlier one resolving later is dropped). */
  async #read(): Promise<StateParams | undefined> {
    const n = ++this.#reads;
    const params = await read<StateParams>(this.host.plugin, 'state.read-params', { ref: this.ref });
    return this.#disposed || n !== this.#reads || !params?.definition ? undefined : params;
  }

  async #load(first: boolean) {
    const params = await this.#read();
    if (!params) return;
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
    const params = await this.#read();
    if (!params || !this.form.value) return;
    this.#base.set(params.values);
    this.form.value.load(params.values as never);
    this.stale.set(false);
  }

  dispose() {
    this.#disposed = true;
    this.#unfollow?.();
    for (const off of this.#offs) off();
  }
}

/** What is being added under a cell (or the root): an action (v5's) or a transformer, its form, Apply and Cancel. */
export class ApplyDraft {
  readonly form = new State<ParamsFormModel<PD.Params> | undefined>(undefined);
  readonly busy = new State(false);
  /** Why it cannot be cancelled now: a run of the engine's state ends, it is never cut short. */
  readonly held: ReadonlyState<string | undefined> = derive(this.busy, (b) =>
    b ? 'It is being applied: undo it once it is done' : undefined,
  );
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

/** The panel's state (viewer › State tree): the rows, the filter, the picked cell, its draft, what is being added. */
export class StateTreePageModel {
  /** The filter: a plain text over label, transformer and ref. */
  readonly query = new State('');
  /** The picked cell (its column shows it). */
  readonly picked = new State<string | undefined>(undefined);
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
  /** The drafts kept, by cell: the picked one's, and those left with edits. */
  readonly #drafts = new Map<string, CellDraft>();
  readonly #draftOffs = new Map<CellDraft, () => void>();
  readonly #edited = new State<ReadonlySet<string>>(new Set());
  /** The cells with edits not updated (a draft left when another was picked): their rows say so. */
  readonly edited: ReadonlyState<ReadonlySet<string>>;
  /** What is being added, kept by parent and item until Apply or Cancel (a pick elsewhere leaves it, not drops it). */
  readonly #adds = new Map<string, ApplyDraft>();
  readonly #offs: (() => void)[] = [];

  #active = true;
  #unfollow?: () => void;
  /** Told when nothing is held any more while it is hidden (an edited cell removed): it may be let go of. */
  onFree?: () => void;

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
    this.edited = this.#edited.asReadonly;
    // the picked cell's draft follows the pick; a picked cell that goes is unpicked, and the drafts of cells that go
    this.#offs.push(
      this.picked.listen((ref) => this.#makeDraft(ref)),
      () => this.#unfollow?.(),
    );
    this.#follow();
  }

  /** Whether it is on screen: hidden, no list is made and no cell read (viewer › State tree, What is kept). */
  setActive(active: boolean) {
    if (active === this.#active) return;
    this.#active = active;
    this.#follow();
  }

  #follow() {
    this.#unfollow?.();
    const active = this.#active;
    const upkeep = () => this.#upkeep();
    this.#unfollow = active ? this.nodes.listen(upkeep) : this.host.plugin.models.stateTree.revision.listen(upkeep);
    if (active) upkeep();
    for (const [ref, d] of this.#drafts) d.follow(active ? this.node(ref) : undefined);
  }

  /** What was of a cell that is gone goes with it: the pick, the drafts, what was being added. */
  #upkeep() {
    const model = this.host.plugin.models.stateTree;
    const p = this.picked.value;
    if (p && !model.has(p)) this.picked.set(undefined);
    for (const [ref, d] of this.#drafts) if (!model.has(ref)) this.#drop(ref, d);
    for (const [key, a] of this.#adds) if (a.parent !== RootRef && !model.has(a.parent)) this.#dropAdd(key, a);
    this.#markEdited();
    if (!this.#active && !this.held) this.onFree?.();
  }

  /**
   * The picked cell's draft: the one kept for it, else a new one. The draft left keeps its edits until its cell goes or
   * the person resets it (its row says it is edited); an unedited one goes.
   */
  #makeDraft(ref: string | undefined) {
    const left = this.#draft.value;
    if (left && left.ref !== ref && !left.dirty.value.length) this.#drop(left.ref, left);
    let next = ref ? this.#drafts.get(ref) : undefined;
    if (ref && !next) {
      next = new CellDraft(this.host, ref);
      if (this.#active) next.follow(this.node(ref));
      this.#drafts.set(ref, next);
      // a reset (or an Update) of a draft not picked: it goes
      const off = next.dirty.listen((d) => {
        if (!d.length && this.#draft.value !== next) this.#drop(ref, next!);
        this.#markEdited();
      });
      this.#draftOffs.set(next, off);
    }
    this.#draft.set(next);
    this.#markEdited();
  }

  #drop(ref: string, d: CellDraft) {
    if (this.#drafts.get(ref) !== d) return;
    this.#drafts.delete(ref);
    this.#draftOffs.get(d)?.();
    this.#draftOffs.delete(d);
    d.dispose();
    if (this.#draft.value === d) this.#draft.set(undefined);
  }

  /** Edits not updated, or something being added: it is not to be let go of. */
  get held(): boolean {
    return this.#adds.size > 0 || this.#edited.value.size > 0;
  }

  #markEdited() {
    const refs = new Set<string>();
    for (const [ref, d] of this.#drafts) if (d.dirty.value.length) refs.add(ref);
    const now = this.#edited.value;
    if (refs.size !== now.size || [...refs].some((r) => !now.has(r))) this.#edited.set(refs);
  }

  #dropAdd(key: string, a: ApplyDraft) {
    this.#adds.delete(key);
    a.dispose();
    if (this.adding.value === a) this.adding.set(undefined);
  }

  /** A cell's node, following the engine. */
  node(ref: string): ReadonlyState<StateNode | undefined> {
    const model = this.host.plugin.models.stateTree;
    return derive(this.nodes, () => model.get(ref));
  }

  /** The row to bring into view (a cell opened at, not one pressed). */
  readonly reveal: Reveal = new State<{ readonly key: string } | undefined>(undefined);

  /**
   * Opens the page at a cell: picked, its ancestors unfolded, the filter cleared when it hides it, its row in view.
   * False when it is gone, or another was picked while the folds opened (that one stays).
   */
  async openAt(ref: string | undefined): Promise<boolean> {
    const model = this.host.plugin.models.stateTree;
    if (!ref || !model.get(ref)) return false;
    const was = this.picked.value;
    const shown = matchesOf(this.nodes.value, this.query.value);
    if (shown && !shown.has(ref)) this.query.set('');
    for (let p = model.get(ref)?.parent; p; p = model.get(p)?.parent) {
      if (model.get(p)?.collapsed) await this.setOpen(p, true);
    }
    if (this.picked.value !== was || !model.has(ref)) return false;
    this.adding.set(undefined);
    this.picked.set(ref);
    this.reveal.set({ key: ref });
    return true;
  }

  /** Picks a cell: the column shows it; what was being added is kept (its "…" choice again resumes it). */
  pick(ref: string | undefined) {
    if (ref !== undefined) this.adding.set(undefined);
    this.picked.set(ref);
  }

  /** A fold: the cell's `cell:collapsed` (`state.set-collapsed`, no step). A filter shows every match open. */
  setOpen(ref: string, open: boolean) {
    if (this.query.value.trim()) return Promise.resolve();
    return this.host.run('state.set-collapsed', { ref, collapsed: !open });
  }

  /** A cell's eye: `state.set-visibility`, on the key Scene's eye of the same cell edits (ui commands §4.8). */
  #eyeSpec(ref: string): TxSpec<boolean> {
    return {
      key: `cell:${ref}/visible`,
      read: derive(this.node(ref), (n) => !n?.hidden),
      send: (visible, o) => this.host.run('state.set-visibility', { selector: ref, visible }, o),
    };
  }

  eye(ref: string): OwnAction {
    return this.host.plugin.commands.transactions.action({ label: 'Visibility' }, this.#eyeSpec(ref));
  }

  /** The eye's press (Space). */
  toggleVisible(ref: string) {
    const visible = (this.eye(ref).on as ReadonlyState<boolean>).value;
    return this.host.plugin.commands.transactions.edit(this.#eyeSpec(ref), !visible);
  }

  /** Retry a failed cell: `state.update { force }` (no step). */
  readonly #pending = new Pending();

  /** A failed cell's Retry (its inspector's, its menu's), at work until the cell ran again. */
  retrying(ref: string): OwnAction {
    return this.#pending.action(ref, { label: 'Retry', icon: 'refresh-cw', run: () => this.retry(ref) });
  }

  retry(ref: string) {
    return this.host.run('state.update', { ref, params: {}, force: true });
  }

  remove(ref: string) {
    return this.host.run('state.remove', { ref });
  }

  /** Starts adding under a cell (or `root`): the column shows its form. */
  startAdding(parent: string, kind: 'action' | 'transformer', item: StateApplicable) {
    const key = `${parent}|${kind}|${item.id}`;
    let a = this.#adds.get(key);
    if (!a) {
      a = new ApplyDraft(this.host, parent, kind, item);
      this.#adds.set(key, a);
    }
    this.adding.set(a);
  }

  /** Cancel: the form shown goes, its values with it; not while it is applied (`held`). */
  cancelAdding() {
    const a = this.adding.value;
    if (!a || a.busy.value) return;
    const key = [...this.#adds].find(([, x]) => x === a)?.[0];
    if (key) this.#dropAdd(key, a);
    else this.adding.set(undefined);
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
  async menu(ref: string): Promise<MenuItem[]> {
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
      ...(failed ? { reason: failed } : {}),
      run: () => this.startAdding(ref, kind, a),
    });
    const items: MenuItem[] = (under?.actions ?? []).map(choice('action'));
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
      items.push({ id: 'retry', separated: true, ...this.retrying(ref) });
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
    for (const [ref, d] of [...this.#drafts]) this.#drop(ref, d);
    for (const [key, a] of [...this.#adds]) this.#dropAdd(key, a);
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
