/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The scene model (plugin › Scene): derived from the engine's state tree, per changed cell. It holds no state of its
// own beyond caches: the bridge writes which cells an update changed, and only those nodes are derived again.

import { transientCells } from '../engine/transient-cells.js';
import { batch, derive, KeyedState, type ReadonlyState, State } from '@molstar/core/reactive';
import type { State as EngineState, StateObjectCell, StateTransform } from '@molstar/core/state';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import type { Transactions, TxSent } from '@molstar/ui/commands/transactions';
import type { EngineDataChange } from '../engine/bridge.js';
import { parsePath, valueAt, withValueAt } from '@molstar/ui/forms/params-paths';
import type { PendingWork, SettleSource } from '../engine/settle.js';
import { DefaultSceneConfig, type SceneConfig } from './scene-config.js';
import { type CurrentSources, currentStructures } from './scene-current.js';
import { entitiesRowStructure, entityRows, type StructureSurvey, surveyStructure } from './scene-facts.js';
import { BuiltInSceneKinds, EngineObjectTypes, EngineTransformers, matchKind } from './scene-kinds.js';
import type {
  CellView,
  CurrentRule,
  Ref,
  SceneFacts,
  SceneGroupState,
  SceneKind,
  SceneModel,
  SceneNode,
} from './scene-types.js';

/** Tags that start with this are the plugin's own (a component's target): kept off `SceneNode.tags`. */
export const InternalTagPrefix = 'struct:';

/** The contents hidden from a structure's components (`contents.set-visibility`), kept on the structure cell. */
export const HiddenContentsTag = `${InternalTagPrefix}contents-hidden:`;

/** A hidden content: its row's id when it is one (an entity, a chain) and what it selects. */
export interface HiddenContent {
  readonly id?: string;
  readonly select: unknown;
}

export function hiddenContents(tags: readonly string[] | undefined): readonly HiddenContent[] {
  const tag = tags?.find((t) => t.startsWith(HiddenContentsTag));
  return tag ? (JSON.parse(tag.slice(HiddenContentsTag.length)) as HiddenContent[]) : [];
}

/**
 * A structure cell's hidden contents (plugin › Scene › Visibility): its `hiddenParts` state flag (no version: hiding
 * evaluates only the components that change, core tree.md "State flags without versions"), each a content as JSON;
 * an older session's tag otherwise.
 */
export function hiddenContentsOf(
  cell: { readonly transform: { readonly tags?: readonly string[] }; readonly state: StateTransform.State } | undefined,
): readonly HiddenContent[] {
  const parts = cell?.state.hiddenParts;
  if (parts?.length) return parts.map((p) => JSON.parse(p) as HiddenContent);
  return hiddenContents(cell?.transform.tags);
}

/** What the scene model reads: the engine's data tree and the bridge's writes. */
export interface SceneModelSource {
  readonly state: EngineState;
  readonly data: ReadonlyState<EngineDataChange>;
}

export interface SceneModelOptions {
  readonly config?: SceneConfig;
  /** Kinds tried before the built-ins (the features' and extensions'). */
  readonly kinds?: readonly SceneKind[];
  /** Runs lazy work off the frame (facts, lazy groups); default a macrotask. */
  readonly schedule?: (work: () => void) => void;
}

const Root = '';
const Empty: readonly SceneNode[] = [];
const Idle: SceneGroupState = { state: 'idle' };
const Pending: SceneGroupState = { state: 'pending' };

interface Survey {
  readonly version: number;
  readonly survey: StructureSurvey;
}

/**
 * A scene node's key for a transaction (ui commands §4.8): its ref and a form path (`type:cartoon/alpha`, ui params §4:
 * the paths a `ParamsFormModel` edits, so a form's key is the cell's) or `visible`.
 */
export const cellKey = (ref: Ref, path: string) => `cell:${ref}/${path}`;

/**
 * A node's params with each open transaction on `cell:<ref>/<path>` laid over (plugin › Models › Overlay): what
 * `scene.read-node` returns and a form loads. `params` itself while none is open; only the records on a key's path
 * copied.
 */
export function composeCell(transactions: Transactions | undefined, ref: Ref, params: object): object {
  if (!transactions || transactions.optimistic.size === 0) return params;
  const prefix = cellKey(ref, '');
  let out = params;
  for (const [key, v] of transactions.optimistic) {
    if (!key.startsWith(prefix)) continue;
    const path = key.slice(prefix.length);
    if (path === 'visible') continue;
    out = withValueAt(out, parsePath(path), v);
  }
  return out;
}

export class StructSceneModel implements SceneModel {
  private readonly nodes = new KeyedState<Ref, SceneNode>(sameNode);
  /** Children by parent (`Root` for the roots), and by `<parent>\0<group>`. */
  private readonly lists = new KeyedState<string, readonly SceneNode[]>(sameList);
  private readonly members = new Map<string, Set<Ref>>();
  private readonly groups = new KeyedState<string, SceneGroupState>(sameGroup);
  private readonly factStates = new KeyedState<Ref, SceneFacts>();
  private readonly surveys = new Map<Ref, Survey>();
  /** Child indices per parent, for the tree they were read from (sibling order). */
  private orderTree: unknown;
  private readonly childIndices = new Map<Ref, Map<Ref, number>>();
  /** Structures whose facts were read: kept computed for each new version. */
  private readonly wanted = new Set<Ref>();
  private readonly registered: SceneKind[] = [];
  private readonly _kinds: State<readonly SceneKind[]>;
  private readonly sources: { focused: State<Ref | undefined>; selection: State<readonly Ref[]> };
  /** The cell's transform version and object each node was derived from: a change of either is a new version. */
  private readonly stamps = new Map<Ref, { transform: string; obj: unknown; hidden: unknown }>();
  private readonly unlisten: () => void;
  private readonly schedule: (work: () => void) => void;
  private readonly config: SceneConfig;
  private revision: number;
  private version = 0;
  private pendingLazy = 0;
  private readonly lazyListeners = new Set<() => void>();
  private disposed = false;

  /** Nodes derived since the model was made: one changed cell is one derivation (plugin › Scene). */
  derivations = 0;
  #transactions: Transactions | undefined;
  #stopTransactions: (() => void) | undefined;
  /** The nodes whose `visible` an open transaction overlays now. */
  #overlaid = new Set<Ref>();

  readonly roots: ReadonlyState<readonly SceneNode[]>;
  readonly current: ReadonlyState<readonly Ref[]>;
  readonly kinds: ReadonlyState<readonly SceneKind[]>;
  /** Which rule chose `current`. */
  readonly currentRule: ReadonlyState<CurrentRule>;

  /** The scene's pending lazy work (facts, lazy groups), for settle (`derived`). */
  readonly settleSource: SettleSource = {
    collect: (out: PendingWork[]) => {
      if (this.pendingLazy > 0) out.push({ kind: 'derived', label: `scene: ${this.pendingLazy} lazy` });
    },
    onChange: (fn) => {
      this.lazyListeners.add(fn);
      return () => this.lazyListeners.delete(fn);
    },
  };

  constructor(
    private readonly source: SceneModelSource,
    options: SceneModelOptions = {},
  ) {
    this.config = options.config ?? DefaultSceneConfig();
    this.schedule = options.schedule ?? ((work) => setTimeout(work, 0));
    this.registered.push(...(options.kinds ?? []));
    this._kinds = new State<readonly SceneKind[]>([...this.registered, ...BuiltInSceneKinds]);
    this.kinds = this._kinds.asReadonly;
    this.roots = derive(this.lists.key(Root), orEmpty);
    this.sources = { focused: new State<Ref | undefined>(undefined), selection: new State<readonly Ref[]>([]) };
    const resolved = derive([this.roots, this.sources.focused, this.sources.selection], (roots, focused, selection) =>
      currentStructures(this.config.scene.current.rule, roots, { focused, selection }),
    );
    this.current = derive(resolved, (r) => r.refs, sameRefs);
    this.currentRule = derive(resolved, (r) => r.rule);
    this.revision = source.data.value.revision;
    this.sync();
    this.unlisten = source.data.listen((change) => this.apply(change));
  }

  node(id: Ref): ReadonlyState<SceneNode | undefined> {
    return this.nodes.key(id);
  }

  /**
   * The transactions whose optimistic `visible` (`cell:<ref>/visible`) the nodes compose (plugin › Models › Overlay):
   * an eye's edit shows in every reader in the flush it is made. Set once by the scene feature.
   */
  set transactions(transactions: Transactions) {
    this.#stopTransactions?.();
    this.#transactions = transactions;
    this.#stopTransactions = transactions.revision.listen(() => this.#overlayChanged());
  }

  /** A node as the engine has it, no edit laid over (History, saving, an agent: plugin › Models › Overlay). */
  committed(id: Ref): SceneNode | undefined {
    const node = this.nodes.get(id);
    if (!node || !this.#overlaid.has(id)) return node;
    const cell = this.source.state.cells.get(id);
    return cell ? { ...node, visible: !cell.state.isHidden } : node;
  }

  /** A node's eye as a transaction (`scene.set-visibility`, one step): its rows show it at once. */
  edit(id: Ref, path: 'visible', commands: () => { run(id: string, args: object, o: object): Promise<TxSent> }) {
    const transactions = this.#transactions;
    if (!transactions) throw new Error('The scene model has no transactions');
    return transactions.begin<boolean>({
      key: cellKey(id, path),
      // the cell's flag after each engine write (the node itself shows the optimistic value)
      read: derive(this.source.data, () => !this.source.state.cells.get(id)?.state.isHidden),
      label: 'Show or hide',
      send: (visible, { gesture }) => commands().run('scene.set-visibility', { node: id, visible }, { gesture }),
    });
  }

  /**
   * A node's param at a form path (`type`, `type:cartoon/alpha`, ui params §4) as a transaction (ui commands §4.8): its
   * key the cell's (`cell:<ref>/<path>`, what `scene.read-node` composes, so the inspector's full form and its quick
   * section are one value), sent through the kind's update command (`{ ref, path, value }`, the path dotted) with the
   * transaction's gesture: a drag live, one step. Each send names only what changed since the last one (the deepest
   * key where they part; a mapped value whose case changed, whole), as a row of a mapped param sets the param whole.
   */
  editParam(
    id: Ref,
    path: string,
    update: string,
    commands: () => { run(id: string, args: object, o: object): Promise<TxSent> },
  ) {
    const transactions = this.#transactions;
    if (!transactions) throw new Error('The scene model has no transactions');
    const steps = parsePath(path);
    const dotted = steps.flatMap((s) => (s.case === undefined ? [s.name] : [s.name, 'params'])).join('.');
    const read = derive(this.source.data, () => valueAt(this.source.state.cells.get(id)?.transform.params, steps));
    let last = read.value;
    return transactions.begin<unknown>({
      key: cellKey(id, path),
      // the cell's param after each engine write
      read,
      equals: (a, b) => a === b || JSON.stringify(a) === JSON.stringify(b),
      label: 'Change a representation',
      send: (value, { gesture }) => {
        const part = partedAt(last, value);
        last = value;
        const at = part ? [dotted, ...part.keys].filter(Boolean).join('.') : dotted;
        return commands().run(update, { ref: id, path: at, value: part ? part.value : value }, { gesture });
      },
    });
  }

  /** A node's param at a form path as an open transaction has it now (undefined: none open); `revision` tells changes. */
  pendingParam(id: Ref, path: string): unknown {
    return this.#transactions?.optimistic.get(cellKey(id, path));
  }

  /** The keys of open `visible` transactions changed: those nodes (and those no longer open) derived again. */
  #overlayChanged() {
    const t = this.#transactions;
    if (!t || this.disposed) return;
    const now = new Set<Ref>();
    for (const key of t.optimistic.keys()) {
      if (key.startsWith('cell:') && key.endsWith('/visible')) now.add(key.slice(5, -8));
    }
    if (!now.size && !this.#overlaid.size) return;
    const refs = new Set([...this.#overlaid, ...now]);
    this.#overlaid = now;
    this.deriveNow([...refs].filter((r) => this.source.state.cells.has(r)));
  }

  /** The node now (no state made). */
  get(id: Ref): SceneNode | undefined {
    return this.nodes.get(id);
  }

  children(id: Ref, group?: string): ReadonlyState<readonly SceneNode[]> {
    if (group === 'entities') this.ensureEntities(id);
    return derive(this.lists.key(group === undefined ? id : `${id}\0${group}`), orEmpty);
  }

  facts(id: Ref): ReadonlyState<SceneFacts | 'pending'> {
    this.wanted.add(id);
    this.ensureSurvey(id);
    return derive(this.factStates.key(id), (f) => f ?? 'pending');
  }

  group(id: Ref, group: string): ReadonlyState<SceneGroupState> {
    return derive(this.groups.key(`${id}\0${group}`), (g) => g ?? Idle);
  }

  /** Registers a kind, tried before the built-ins and the kinds registered before it; the scene is derived again. */
  registerKind(kind: SceneKind): () => void {
    this.registered.unshift(kind);
    this._kinds.set([...this.registered, ...BuiltInSceneKinds]);
    this.sync();
    return () => {
      const i = this.registered.indexOf(kind);
      if (i < 0) return;
      this.registered.splice(i, 1);
      this._kinds.set([...this.registered, ...BuiltInSceneKinds]);
      if (!this.disposed) this.sync();
    };
  }

  /**
   * Follows what the current rule reads besides the scene (the selection model's focus and structures); one source
   * at a time, the last connected wins.
   */
  connectCurrent(sources: CurrentSources): () => void {
    const offs: (() => void)[] = [];
    if (sources.focused) {
      const s = sources.focused;
      this.sources.focused.set(s.value);
      offs.push(s.listen((v) => this.sources.focused.set(v)));
    }
    if (sources.selection) {
      const s = sources.selection;
      this.sources.selection.set(s.value);
      offs.push(s.listen((v) => this.sources.selection.set(v)));
    }
    return () => {
      for (const off of offs) off();
      batch(() => {
        if (sources.focused) this.sources.focused.set(undefined);
        if (sources.selection) this.sources.selection.set([]);
      });
    };
  }

  /** The structures a target with `named` structures resolves in, and the rule that chose them (F-STRUCT-8). */
  resolveStructures(named?: readonly Ref[]): { refs: readonly Ref[]; rule: CurrentRule } {
    return currentStructures(this.config.scene.current.rule, this.roots.value, {
      named,
      focused: this.sources.focused.value,
      selection: this.sources.selection.value,
    });
  }

  /** The structure node `id` belongs to (itself, a component's, a representation's, an Entities row's), if any. */
  structureOf(id: Ref): Ref | undefined {
    let node = this.nodes.get(id);
    if (!node) {
      // an Entities row is no cell: its id names its structure (plugin › Scene › Entities)
      const s = entitiesRowStructure(id);
      return s !== undefined && this.nodes.get(s)?.kind === 'structure' ? s : undefined;
    }
    while (node && node.kind !== 'structure')
      node = node.parent === undefined ? undefined : this.nodes.get(node.parent);
    return node?.id;
  }

  /** The engine's structure of a structure-kind node (internal: features only). */
  structureData(id: Ref): Structure | undefined {
    const obj = this.source.state.cells.get(id)?.obj;
    return obj?.type.name === EngineObjectTypes.structure ? (obj.data as Structure) : undefined;
  }

  /**
   * Derives `refs` from the engine's tree now (plugin › Scene): a lane run's engine updates reach the model once, at
   * its transaction's end, so what the run built is derived early for the command it composes next (a load's
   * structures before its representation preset). The end's write derives them again. The one exception to one derive
   * per transaction (plugin › Engine bridge).
   */
  deriveNow(refs: readonly Ref[]) {
    if (this.disposed || !refs.length) return;
    const dirty = new Set<string>();
    batch(() => {
      for (const ref of refs.length > 1 ? byDepth(refs, this.source.state.cells) : refs) this.derive(ref, dirty);
      this.rebuild(dirty);
    });
  }

  dispose() {
    if (this.disposed) return;
    this.disposed = true;
    this.#stopTransactions?.();
    this.unlisten();
    this.lazyListeners.clear();
  }

  // --- derivation ---------------------------------------------------------------------------------------------------

  private apply(change: EngineDataChange) {
    if (this.disposed) return;
    // a write missed (two in one flush) is caught by a full sync
    if (change.revision !== this.revision + 1) {
      this.revision = change.revision;
      this.sync();
      return;
    }
    this.revision = change.revision;
    const dirty = new Set<string>();
    batch(() => {
      for (const ref of change.removed) this.remove(ref, dirty);
      const cells = this.source.state.cells;
      const changed = change.changed.length > 1 ? byDepth(change.changed, cells) : change.changed;
      for (const ref of changed) this.derive(ref, dirty);
      this.rebuild(dirty);
    });
  }

  /** Every cell derived again (a kind registered, a write missed). */
  private sync() {
    const dirty = new Set<string>();
    batch(() => {
      const state = this.source.state;
      const seen = new Set<Ref>();
      const visit = (ref: Ref) => {
        seen.add(ref);
        this.derive(ref, dirty);
        const children = state.tree.children.get(ref);
        if (children) for (const c of children.values()) visit(c);
      };
      visit(state.tree.root.ref);
      for (const ref of [...this.nodes.values.keys()]) if (!seen.has(ref)) this.remove(ref, dirty);
      this.rebuild(dirty);
    });
  }

  private derive(ref: Ref, dirty: Set<string>) {
    this.derivations++;
    const cell = this.source.state.cells.get(ref);
    if (!cell) {
      this.remove(ref, dirty);
      return;
    }
    // a drawing, not the document (plugin › Engine › Transient cells)
    const view = transientCells(this.source.state)?.isTransient(cell.transform) ? undefined : this.cellView(cell);
    const kind = view && matchKind(this._kinds.value, view);
    if (!kind || !view) {
      this.remove(ref, dirty);
      return;
    }
    const p = kind.parent(view);
    const parent = p === 'skip-to-parent' ? this.nodeAncestor(view.parent) : p;
    const prev = this.nodes.get(ref);
    let next = this.makeNode(cell, view, kind, parent);
    // a cell cleared below a Null object (an emptied component's representation) keeps the name it had: its object
    // gone, its kind's generic name would replace "Ball & Stick" while the entity is hidden
    if (!cell.obj && cell.status === 'ok' && prev && prev.kind === next.kind && prev.label !== next.label)
      next = { ...next, label: prev.label };
    const stamp = this.stamps.get(ref);
    // the hidden contents are a flag without a version: their change reads the Entities rows again in place, from the
    // survey the node has (no new version, so no lazy group made pending: no "Loading…" row for an eye)
    const hidden = cell.state.hiddenParts;
    const sameStamp = stamp?.transform === cell.transform.version && stamp.obj === cell.obj;
    if (prev && sameStamp && sameNodeContent(prev, next)) {
      if (stamp.hidden !== hidden) {
        this.stamps.set(ref, { ...stamp, hidden });
        this.refreshEntities(prev);
      }
      return;
    }
    this.stamps.set(ref, { transform: cell.transform.version, obj: cell.obj, hidden });
    const node = { ...next, version: ++this.version } as SceneNode;
    if (prev && (prev.parent !== node.parent || prev.group !== node.group)) this.leave(prev, dirty);
    this.join(node, dirty);
    this.nodes.set(ref, node);
    if (prev ? prev.version !== node.version : this.wanted.has(ref)) this.invalidateLazy(ref);
    // `config.scene.facts.lazy` off: facts computed for every structure as it is made or changed
    if (node.kind === 'structure' && !this.config.scene.facts.lazy) this.ensureSurvey(ref);
  }

  private makeNode(cell: StateObjectCell, view: CellView, kind: SceneKind, parent: Ref | undefined): SceneNode {
    const tags = cell.transform.tags;
    const status = cell.status;
    const state = status === 'ok' ? 'ok' : status === 'error' ? 'error' : 'pending';
    const opens = kind.opens?.(view);
    return {
      id: cell.transform.ref,
      kind: kind.kind,
      parent,
      group: kind.group,
      label: kind.label(view),
      tags: tags ? tags.filter((t) => !t.startsWith(InternalTagPrefix)) : Empty_,
      visible: this.#visibleOf(cell),
      state,
      error:
        state === 'error'
          ? {
              code: 'struct.engine.cell-failed',
              severity: 'error',
              message: cell.errorText ?? 'The cell failed',
              source: cell.transform.ref,
            }
          : undefined,
      opens,
      ...(kind.update ? { update: kind.update } : {}),
      version: 0,
    };
  }

  /** The eye, committed ⊕ pending: an open transaction's value over the cell's flag. */
  #visibleOf(cell: StateObjectCell): boolean {
    const t = this.#transactions;
    if (t && this.#overlaid.has(cell.transform.ref)) {
      const v = t.optimistic.get(cellKey(cell.transform.ref, 'visible'));
      if (typeof v === 'boolean') return v;
    }
    return !cell.state.isHidden;
  }

  private cellView(cell: StateObjectCell): CellView {
    const t = cell.transform;
    const parent = t.parent === t.ref ? undefined : t.parent;
    const obj = cell.obj;
    return {
      ref: t.ref,
      transformer: t.transformer.id,
      params: (t.params ?? {}) as object,
      parent,
      structureRef: this.structureAncestor(parent),
      objectType: obj?.type.name ?? '',
      objectLabel: obj ? objectLabel(cell, obj) : t.transformer.definition.display.name,
    };
  }

  private nodeAncestor(ref: Ref | undefined): Ref | undefined {
    const cells = this.source.state.cells;
    while (ref !== undefined) {
      if (this.nodes.has(ref)) return ref;
      const t = cells.get(ref)?.transform;
      if (!t || t.parent === t.ref) return undefined;
      ref = t.parent;
    }
    return undefined;
  }

  private structureAncestor(ref: Ref | undefined): Ref | undefined {
    const cells = this.source.state.cells;
    while (ref !== undefined) {
      if (this.nodes.get(ref)?.kind === 'structure') return ref;
      const t = cells.get(ref)?.transform;
      if (!t || t.parent === t.ref) return undefined;
      ref = t.parent;
    }
    return undefined;
  }

  private join(node: SceneNode, dirty: Set<string>) {
    const parent = node.parent ?? Root;
    this.member(parent).add(node.id);
    dirty.add(parent);
    if (node.group !== undefined && node.parent !== undefined) {
      const key = `${parent}\0${node.group}`;
      this.member(key).add(node.id);
      dirty.add(key);
    }
  }

  private leave(node: SceneNode, dirty: Set<string>) {
    const parent = node.parent ?? Root;
    this.members.get(parent)?.delete(node.id);
    dirty.add(parent);
    if (node.group !== undefined && node.parent !== undefined) {
      const key = `${parent}\0${node.group}`;
      this.members.get(key)?.delete(node.id);
      dirty.add(key);
    }
  }

  private remove(ref: Ref, dirty: Set<string>) {
    const node = this.nodes.get(ref);
    if (!node) return;
    this.leave(node, dirty);
    this.nodes.delete(ref);
    this.stamps.delete(ref);
    this.invalidateLazy(ref);
    // a node gone while its cell stays (no kind matches it now): its children sit elsewhere
    const children = this.members.get(ref);
    if (children?.size && this.source.state.cells.has(ref)) for (const c of [...children]) this.derive(c, dirty);
  }

  private member(key: string) {
    let set = this.members.get(key);
    if (!set) {
      set = new Set();
      this.members.set(key, set);
    }
    return set;
  }

  private rebuild(dirty: Set<string>) {
    for (const key of dirty) {
      const set = this.members.get(key);
      if (!set || set.size === 0) {
        this.members.delete(key);
        this.lists.delete(key);
        continue;
      }
      const list: SceneNode[] = [];
      for (const ref of set) {
        const n = this.nodes.get(ref);
        if (n) list.push(n);
      }
      if (list.length > 1) this.inTreeOrder(list);
      this.lists.set(key, list);
    }
  }

  /**
   * Siblings in the engine tree's order (plugin › Scene): a node made again (an undo, a session) sits where its cell
   * is, not last. Each node's path of child indices from the root, compared; the indices cached per tree.
   */
  private inTreeOrder(list: SceneNode[]) {
    const paths = new Map<Ref, number[]>();
    for (const n of list) paths.set(n.id, this.treePath(n.id));
    list.sort((a, b) => {
      const pa = paths.get(a.id)!;
      const pb = paths.get(b.id)!;
      const n = Math.min(pa.length, pb.length);
      for (let i = 0; i < n; i++) if (pa[i] !== pb[i]) return pa[i] - pb[i];
      return pa.length - pb.length;
    });
  }

  private treePath(ref: Ref): number[] {
    const cells = this.source.state.cells;
    const path: number[] = [];
    let t = cells.get(ref)?.transform;
    while (t && t.parent !== t.ref) {
      path.push(this.childIndex(t.parent, t.ref));
      t = cells.get(t.parent)?.transform;
    }
    return path.reverse();
  }

  private childIndex(parent: Ref, child: Ref): number {
    const tree = this.source.state.tree;
    if (tree !== this.orderTree) {
      this.orderTree = tree;
      this.childIndices.clear();
    }
    let indices = this.childIndices.get(parent);
    if (!indices) {
      indices = new Map();
      let i = 0;
      for (const c of tree.children.get(parent)?.values() ?? []) indices.set(c, i++);
      this.childIndices.set(parent, indices);
    }
    return indices.get(child) ?? -1;
  }

  // --- lazy contents and facts --------------------------------------------------------------------------------------

  /**
   * A node's version moved or it went: its caches go; facts that were read and an expanded Entities group are computed
   * again for the new version (a switch, the structure's object made after the read), never left pending.
   */
  private invalidateLazy(ref: Ref) {
    const key = `${ref}\0entities`;
    const expanded = this.groups.has(key);
    if (!this.surveys.has(ref) && !expanded && !this.wanted.has(ref)) return;
    this.surveys.delete(ref);
    this.factStates.delete(ref);
    if (expanded) {
      const old = this.lists.get(key);
      if (old) for (const e of old) this.lists.delete(e.id);
      this.lists.delete(key);
      this.groups.delete(key);
    }
    if (this.nodes.get(ref)?.kind !== 'structure') {
      this.wanted.delete(ref);
      return;
    }
    if (this.wanted.has(ref)) this.ensureSurvey(ref);
    if (expanded) this.ensureEntities(ref);
  }

  private ensureSurvey(id: Ref, then?: (s: StructureSurvey, node: SceneNode) => void) {
    const node = this.nodes.get(id);
    if (!node || node.kind !== 'structure') return;
    const cached = this.surveys.get(id);
    if (cached && cached.version === node.version) {
      then?.(cached.survey, node);
      return;
    }
    this.lazy(() => {
      const now = this.nodes.get(id);
      if (!now || now.version !== node.version) return;
      const data = this.structureData(id);
      if (!data) return;
      let entry = this.surveys.get(id);
      if (!entry || entry.version !== now.version) {
        entry = { version: now.version, survey: surveyStructure(data) };
        this.surveys.set(id, entry);
        this.factStates.set(id, entry.survey.facts);
      }
      then?.(entry.survey, now);
    });
  }

  private ensureEntities(id: Ref) {
    const key = `${id}\0entities`;
    if (this.groups.has(key)) return;
    if (this.nodes.get(id)?.kind !== 'structure') return;
    this.groups.set(key, Pending);
    this.ensureSurvey(id, (survey, node) => {
      const hidden = hiddenContentsOf(this.source.state.cells.get(id));
      const rows = entityRows(node, survey, new Set(hidden.flatMap((h) => (h.id ? [h.id] : []))));
      batch(() => {
        this.lists.set(key, rows.entities);
        for (const [entity, chains] of rows.chains) this.lists.set(entity, chains);
        this.groups.set(key, { state: 'ready', count: rows.entities.length });
      });
    });
  }

  /** A structure's Entities rows, when made, read again with its hidden contents now (the survey kept). */
  private refreshEntities(node: SceneNode) {
    const key = `${node.id}\0entities`;
    const survey = this.surveys.get(node.id);
    if (this.groups.get(key)?.state !== 'ready' || !survey || survey.version !== node.version) return;
    const hidden = hiddenContentsOf(this.source.state.cells.get(node.id));
    const rows = entityRows(node, survey.survey, new Set(hidden.flatMap((h) => (h.id ? [h.id] : []))));
    this.lists.set(key, rows.entities);
    for (const [entity, chains] of rows.chains) this.lists.set(entity, chains);
  }

  private lazy(work: () => void) {
    this.pendingLazy++;
    this.schedule(() => {
      try {
        if (!this.disposed) work();
      } finally {
        this.pendingLazy--;
        for (const fn of this.lazyListeners) fn();
      }
    });
  }
}

const Empty_: readonly string[] = [];

function orEmpty(list: readonly SceneNode[] | undefined) {
  return list ?? Empty;
}

/** The object's label; a root structure's (from a model or a trajectory), its entry id. */
function objectLabel(cell: StateObjectCell, obj: NonNullable<StateObjectCell['obj']>) {
  const t = cell.transform.transformer.id;
  const root = t === EngineTransformers.structureFromModel || t === EngineTransformers.structureFromTrajectory;
  if (!root || obj.type.name !== EngineObjectTypes.structure) return obj.label;
  return (obj.data as Structure).model?.entryId || obj.label;
}

/** Changed refs parent-first (a node's parent is derived before it). */
function byDepth(refs: readonly Ref[], cells: EngineState['cells']): readonly Ref[] {
  const depth = new Map<Ref, number>();
  for (const ref of refs) {
    let d = 0;
    let t = cells.get(ref)?.transform;
    while (t && t.parent !== t.ref) {
      d++;
      t = cells.get(t.parent)?.transform;
    }
    depth.set(ref, d);
  }
  return [...refs].sort((a, b) => depth.get(a)! - depth.get(b)!);
}

function sameNodeContent(a: SceneNode, b: SceneNode) {
  return (
    a.kind === b.kind &&
    a.parent === b.parent &&
    a.group === b.group &&
    a.label === b.label &&
    a.visible === b.visible &&
    a.state === b.state &&
    a.error?.message === b.error?.message &&
    a.opens === b.opens &&
    a.update === b.update &&
    a.fetch?.state === b.fetch?.state &&
    sameStrings(a.tags, b.tags)
  );
}

function sameNode(a: SceneNode, b: SceneNode) {
  return a === b || (a.version === b.version && sameNodeContent(a, b));
}

function sameStrings(a: readonly string[], b: readonly string[]) {
  if (a === b) return true;
  if (a.length !== b.length) return false;
  for (let i = 0; i < a.length; i++) if (a[i] !== b[i]) return false;
  return true;
}

function sameList(a: readonly SceneNode[], b: readonly SceneNode[]) {
  if (a === b) return true;
  if (a.length !== b.length) return false;
  for (let i = 0; i < a.length; i++) if (a[i] !== b[i]) return false;
  return true;
}

function sameRefs(a: readonly Ref[], b: readonly Ref[]) {
  return sameStrings(a, b);
}

function sameGroup(a: SceneGroupState, b: SceneGroupState) {
  return a.state === b.state && a.count === b.count;
}

/**
 * Where two values of one param part: the deepest key (dotted keys from the param) and the value there; a mapped value
 * whose case changed parts at itself; undefined when they part in more than one place (sent whole) or not at all.
 */
function partedAt(a: unknown, b: unknown): { keys: string[]; value: unknown } | undefined {
  const plain = (v: unknown): v is Record<string, unknown> =>
    !!v && typeof v === 'object' && !Array.isArray(v) && Object.getPrototypeOf(v) === Object.prototype;
  const keys: string[] = [];
  let x = a;
  let y = b;
  for (;;) {
    const p = x;
    const q = y;
    if (!plain(p) || !plain(q)) break;
    if ('name' in p && 'params' in p && p.name !== q.name) break;
    const differ = [...new Set([...Object.keys(p), ...Object.keys(q)])].filter(
      (k) => JSON.stringify(p[k]) !== JSON.stringify(q[k]),
    );
    if (differ.length !== 1) return keys.length ? { keys, value: q } : undefined;
    keys.push(differ[0]);
    x = p[differ[0]];
    y = q[differ[0]];
  }
  return keys.length ? { keys, value: y } : undefined;
}
