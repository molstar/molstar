/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Taylor Hoffmann <taylor@hoffmann.io>
 */

import { StateObject, type StateObjectCell, StateObjectSelector } from './object.js';
import { StateTree } from './tree.js';
import { StateTransform } from './transform.js';
import { StateTransformer } from './transformer.js';
import { type RuntimeContext, Task } from '@molstar/core/task';
import { StateSelection } from './state/selection.js';
import { RxEventHelper } from '@molstar/core/util/rx-event-helper';
import { StateBuilder } from './state/builder.js';
import { findDeletes, findEditedDeletes, findEditedRoots, findUpdateRoots } from './state/diff.js';
import type { StateAction } from './action.js';
import { StateActionManager } from './action/manager.js';
import type { TransientTree } from './tree/transient.js';
import { LogEntry } from '@molstar/core/util/log-entry';
import { now, formatTimespan } from '@molstar/core/util/now';
import { ParamDefinition } from '@molstar/core/util/param-definition';
import { StateTreeSpine } from './tree/spine.js';
import { AsyncQueue } from '@molstar/core/util/async-queue';
import { arrayEqual, arraySetAdd, arraySetRemove } from '@molstar/core/util/array';
import { UniqueArray } from '@molstar/core/data/generic/unique-array';
import { assignIfUndefined } from '@molstar/core/util/object';
import { SortedArray } from '@molstar/core/data/int/sorted-array';

export { State, StateTreeCycleError };

/**
 * Thrown when a cycle is detected in the state-tree dependency graph
 * (the cross-edges defined by `transform.dependsOn` and effective
 * dependencies derived from params). `cycle` holds the closed path,
 * e.g. `['A', 'B', 'A']`.
 */
class StateTreeCycleError extends Error {
  readonly cycle: StateTransform.Ref[];
  constructor(cycle: StateTransform.Ref[]) {
    super(`Cyclic state-tree dependency detected: ${cycle.join(' -> ')}`);
    this.name = 'StateTreeCycleError';
    this.cycle = cycle;
  }
}

class State {
  private _tree: TransientTree;

  protected errorFree = true;
  /**
   * the cells are in line with the tree (README invariant 2): false after an update that threw or a fast track with an
   * uncounted write, until a whole-tree diff completes (reconcile.md §2)
   */
  protected cellsInSync = true;

  private ev = RxEventHelper.create();

  readonly globalContext: unknown = void 0;
  readonly events = {
    cell: {
      stateUpdated: this.ev<State.ObjectEvent & { cell: StateObjectCell }>(),
      created: this.ev<State.ObjectEvent & { cell: StateObjectCell }>(),
      removed: this.ev<State.ObjectEvent & { parent: StateTransform.Ref }>(),
    },
    object: {
      updated: this.ev<
        State.ObjectEvent & { action: 'in-place' | 'recreate'; obj: StateObject; oldObj?: StateObject; oldData?: any }
      >(),
      created: this.ev<State.ObjectEvent & { obj: StateObject }>(),
      removed: this.ev<State.ObjectEvent & { obj?: StateObject }>(),
    },
    log: this.ev<LogEntry>(),
    changed: this.ev<{ state: State; inTransaction: boolean }>(),
    historyUpdated: this.ev<{ state: State }>(),
  };

  readonly behaviors = {
    currentObject: this.ev.behavior<State.ObjectEvent>({ state: this, ref: StateTransform.RootRef }),
    isUpdating: this.ev.behavior<boolean>(false),
  };

  readonly actions = new StateActionManager();

  readonly runTask: <T>(task: Task<T>) => Promise<T>;

  get tree(): StateTree {
    return this._tree;
  }
  get transforms() {
    return (this._tree as StateTree).transforms;
  }
  get current() {
    return this.behaviors.currentObject.value.ref;
  }
  get root() {
    return this.cells.get((this._tree as StateTree).root.ref)!;
  }

  build() {
    const builder = new StateBuilder.Root(this.tree, this);
    this.builderFlagMarks.set(builder.editInfo, this.flagWrites);
    return builder;
  }

  /**
   * Flag writes by `updateCellState`: ref → flag → the number of its latest write and the value written. A builder's
   * tree is a snapshot of the tree it was made on, which keeps its identity across flag writes, so its commit carries
   * the flags written later over (tree.md §4), and only those: a flag the builder set itself stays.
   */
  private flagWrites = 0;
  private flagLog: FlagLog = new Map();
  private builderFlagMarks = new WeakMap<StateBuilder.EditInfo, number>();
  /**
   * The flag writes in order (write number, ref), so a commit visits only the refs written after its builder's mark,
   * not every ref ever flagged (perf-audit-2 03/P17). Compacted to each ref's last write when it grows.
   */
  private flagWriteOrder: { n: number[]; refs: StateTransform.Ref[] } = { n: [], refs: [] };

  private logFlagWrite(n: number, ref: StateTransform.Ref) {
    const order = this.flagWriteOrder;
    order.n.push(n);
    order.refs.push(ref);
    if (order.n.length > 2 * this.flagLog.size + 64) {
      // a ref is written after a mark iff its last write is: keep the last write of each ref still logged
      const last: [number, StateTransform.Ref][] = [];
      for (const [r, writes] of this.flagLog) {
        let m = 0;
        for (const k of StateFlags) if (writes[k] && writes[k]!.n > m) m = writes[k]!.n;
        last.push([m, r]);
      }
      last.sort((a, b) => a[0] - b[0]);
      this.flagWriteOrder = { n: last.map((e) => e[0]), refs: last.map((e) => e[1]) };
    }
  }

  private carryFlagWrites(editInfo: StateBuilder.EditInfo, tree: TransientTree) {
    const mark = this.builderFlagMarks.get(editInfo) ?? 0;
    if (mark === this.flagWrites) return;
    const order = this.flagWriteOrder;
    const visited = new Set<StateTransform.Ref>();
    for (let i = SortedArray.findPredecessorIndex(order.n as any as SortedArray, mark + 1); i < order.n.length; i++) {
      const ref = order.refs[i];
      if (visited.has(ref)) continue;
      visited.add(ref);
      const writes = this.flagLog.get(ref);
      if (!writes || !tree.transforms.has(ref)) continue;
      const state = tree.transforms.get(ref).state;
      let update: Partial<StateTransform.State> | undefined;
      for (const k of StateFlags) {
        const w = writes[k];
        if (!w || w.n <= mark || StateTransform.sameStateValue(k, state[k], w.value)) continue;
        if (!update) update = {};
        (update as Record<string, unknown>)[k] = w.value;
      }
      if (update) tree.assignState(ref, update);
    }
  }

  readonly cells: State.Cells = new Map();
  private spine = new StateTreeSpine.Impl(this.cells);

  private refResolvers: [name: string, resolver: State.RefResolver, indexNames: State.IndexNames | undefined][] = [];

  /**
   * What stands for a name in params where no node has that ref. `indexNames`: the nodes that have names, so that what
   * names one depends on it and reads its data (dependencies.md §2). `resolver`: the data of a name no node has; no
   * dependency comes of it.
   */
  registerRefResolver(name: string, resolver: State.RefResolver, indexNames?: State.IndexNames) {
    this.refResolvers.push([name, resolver, indexNames]);
    this.names = undefined;
  }

  removeRefResolver(name: string) {
    this.refResolvers = this.refResolvers.filter((r) => r[0] !== name);
    this.names = undefined;
  }

  tryGetCellData = <T extends StateObject>(ref: StateTransform.Ref) => {
    const node = this.findRef(ref);
    const ret = node === undefined ? this.dataOfName(ref) : this.cells.get(node)?.obj?.data;
    if (ret === undefined) throw new Error(`Cell '${ref}' data undefined.`);
    return ret as T extends StateObject<infer D> ? D : never;
  };

  /** `tryGetCellData` for the node `reader`: not what it is refused (dependencies.md §2). */
  private getDataFor = (ref: StateTransform.Ref, reader: StateTransform.Ref) => {
    const why = ref === reader ? 'itself' : this.dependencyWaiters.refused.get(reader)?.get(ref);
    if (why && why !== 'none') throw new Error(this.refusalText(reader, ref, why));
    return this.tryGetCellData(ref);
  };

  /** The nodes that have names, of the tree as it is: made when one is looked up, once a pass (one walk of the tree). */
  private names: Map<string, StateTransform.Ref> | undefined;

  /** The node that `ref` is, or names (`registerRefResolver`): for the data and for the dependency. */
  private findRef = (ref: StateTransform.Ref): StateTransform.Ref | undefined => {
    if (this.tree.transforms.has(ref)) return ref;
    if (!this.names) {
      this.names = new Map();
      for (const [, , indexNames] of this.refResolvers)
        for (const [name, node] of indexNames?.(this.tree) ?? []) if (!this.names.has(name)) this.names.set(name, node);
    }
    return this.names.get(ref);
  };

  private dataOfName(name: string) {
    for (const [, resolver] of this.refResolvers) {
      const data = resolver(this, name);
      if (data !== undefined) return data;
    }
  }

  /** The names in params that stand for nothing, or for what the node cannot depend on: it is evaluated without them. */
  unresolvedNames(): State.UnresolvedName[] {
    const out: State.UnresolvedName[] = [];
    for (const [ref, names] of this.dependencyWaiters.refused) {
      if (!this.cells.has(ref)) continue;
      for (const [name, why] of names) {
        if (why === 'none' && this.dataOfName(name) !== undefined) continue;
        out.push({ ref, name, why, message: this.refusalText(ref, name, why) });
      }
    }
    return out;
  }

  private refusalText(ref: StateTransform.Ref, name: string, why: State.UnresolvedName['why']) {
    const cell = this.cells.get(ref);
    const label = cell?.obj?.label || cell?.transform.transformer.definition.display?.name || ref;
    if (why === 'none') return `There is no '${name}', which ${label} names: made without it`;
    const what = { itself: 'is itself', child: 'is made from it', cycle: 'depends on it' }[why];
    return `${label} names '${name}', which ${what}: made without it`;
  }

  private namesSaid = new Set<string>();

  /** Logs each name that became unresolved, once: a name nothing has once for all that name it. */
  private sayUnresolvedNames() {
    if (this.namesSaid.size === 0 && this.dependencyWaiters.refused.size === 0) return;
    const said = new Set<string>();
    for (const { ref, name, why, message } of this.unresolvedNames()) {
      const key = why === 'none' ? name : `${name} ${why} ${ref}`;
      if (!this.namesSaid.has(key) && !said.has(key)) this.events.log.next(LogEntry.warning(message));
      said.add(key);
    }
    this.namesSaid = said;
  }

  private historyCapacity = 5;
  private history: [StateTree, string][] = [];

  private addHistory(tree: StateTree, label?: string) {
    if (this.historyCapacity === 0) return;

    this.history.unshift([tree, label || 'Update']);
    if (this.history.length > this.historyCapacity) this.history.pop();

    this.events.historyUpdated.next({ state: this });
  }

  private clearHistory() {
    if (this.history.length === 0) return;
    this.history = [];
    this.events.historyUpdated.next({ state: this });
  }

  get latestUndoLabel() {
    return this.history.length > 0 ? this.history[0][1] : void 0;
  }

  get canUndo() {
    return this.history.length > 0;
  }

  private undoingHistory = false;

  undo() {
    return Task.create('Undo', async (ctx) => {
      const e = this.history.shift();
      if (!e) return;
      this.events.historyUpdated.next({ state: this });
      this.undoingHistory = true;
      try {
        await this.updateTree(e[0], { canUndo: false }).runInContext(ctx);
      } finally {
        this.undoingHistory = false;
      }
    });
  }

  getSnapshot(): State.Snapshot {
    return { tree: StateTree.toJSON(this._tree) };
  }

  setSnapshot(snapshot: State.Snapshot, options?: Partial<State.UpdateOptions>) {
    const tree = StateTree.fromJSON(snapshot.tree);
    return this.updateTree(tree, options);
  }

  setCurrent(ref: StateTransform.Ref) {
    this.behaviors.currentObject.next({ state: this, ref });
  }

  updateCellState(
    ref: StateTransform.Ref,
    stateOrProvider: ((old: StateTransform.State) => Partial<StateTransform.State>) | Partial<StateTransform.State>,
  ) {
    const cell = this.cells.get(ref);
    if (!cell) return;

    const update = typeof stateOrProvider === 'function' ? stateOrProvider(cell.state) : stateOrProvider;

    const written =
      update && StateFlags.filter((k) => k in update && !StateTransform.sameStateValue(k, update[k], cell.state[k]));
    if (StateTransform.assignState(cell.state, update)) {
      cell.transform = this._tree.assignState(cell.transform.ref, update);
      const n = ++this.flagWrites;
      let writes = this.flagLog.get(ref);
      if (!writes) this.flagLog.set(ref, (writes = {}));
      for (const k of written!) (writes as Record<string, unknown>)[k] = { n, value: update![k] };
      this.logFlagWrite(n, ref);
      this.events.cell.stateUpdated.next({ state: this, ref, cell });
    }
  }

  dispose() {
    // Dispose every still-live cell so transformer dispose callbacks
    // (e.g. WebGL/GL buffer cleanup) actually run. Without this,
    // calling dispose() on a State that still has cells leaks any
    // resources held by transformer dispose callbacks because they
    // would only fire on per-cell deletion (see updateNode/findDeletes).
    const refs: StateTransform.Ref[] = [];
    StateTree.doPostOrder(this._tree, this._tree.root, { refs }, (n, _, s) => {
      s.refs.push(n.ref);
    });
    for (let i = refs.length - 1; i >= 0; i--) {
      const cell = (this.cells as Map<StateTransform.Ref, StateObjectCell>).get(refs[i]);
      if (!cell) continue;
      try {
        dispose(cell.transform, cell.obj, cell.transform.params, cell.cache, this.globalContext);
      } catch (e) {
        console.warn('Error in transformer dispose during State.dispose', e);
      }
    }

    this.ev.dispose();
    this.actions.dispose();
  }

  /**
   * Select Cells using the provided selector.
   * @example state.query(StateSelection.Generators.byRef('test').ancestorOfType(type))
   * @example state.query('test')
   */
  select<C extends StateObjectCell>(selector: StateSelection.Selector<C>) {
    return StateSelection.select(selector, this);
  }

  /**
   * Select Cells by building a query generated on the fly.
   * @example state.select(q => q.byRef('test').subtree())
   */
  selectQ<C extends StateObjectCell>(selector: (q: typeof StateSelection.Generators) => StateSelection.Selector<C>) {
    if (typeof selector === 'string') return StateSelection.select(selector, this);
    return StateSelection.select(selector(StateSelection.Generators), this);
  }

  /**
   * Creates a Task that applies the specified StateAction (i.e. must use run* on the result)
   * If no ref is specified, apply to root.
   */
  applyAction<A extends StateAction>(
    action: A,
    params: StateAction.Params<A>,
    ref: StateTransform.Ref = StateTransform.RootRef,
  ): Task<void> {
    return Task.create('Apply Action', (ctx) => {
      const cell = this.cells.get(ref);
      if (!cell) throw new Error(`'${ref}' does not exist.`);
      if (cell.status !== 'ok') throw new Error(`Action cannot be applied to a cell with status '${cell.status}'`);

      return runTask(action.definition.run({ ref, cell, a: cell.obj!, params, state: this }, this.globalContext), ctx);
    });
  }

  private inTransaction = false;
  /** The records of the transactions open now, in the order they began. */
  private transactionFailures: TransactionFailures[] = [];
  /** The cells in error now: a transaction starts from them, whatever the size of the tree. */
  private failing = new Set<Ref>();

  private beginFailures(): TransactionFailures {
    const before = new Set(this.failing);
    const failures: TransactionFailures = { before, cells: new Map(), untold: [], touched: undefined };
    this.transactionFailures.push(failures);
    return failures;
  }

  /** Runs what puts a tree back: nothing stops it, so that no cell is left stopped by what stopped the edits. */
  private runRevert<T>(task: Task<T>, ctx: RuntimeContext) {
    // (a task with no observer does not yield)
    return ctx.isSynchronous ? task.run() : task.run(() => {});
  }

  /** The cells that failed in a transaction and are in error still (one removed or mended since is not). */
  private stillFailed(failures: TransactionFailures): State.FailedCell[] {
    const out: State.FailedCell[] = [];
    for (const [ref, label] of failures.cells) {
      const cell = this.cells.get(ref);
      if (cell?.status === 'error') out.push({ ref, label, errorText: cell.errorText ?? '' });
    }
    return out;
  }

  /**
   * Apply series of updates to the state. If any of them fail, revert to the original state (state/_spec/reconcile.md
   * §1): on a throw, and for a cell that failed in it. The latter resolves: `onReverted` is told which cells, and
   * without it a transaction around this one is reverted for them too. With `canUndo`, one that left the tree as it was
   * is no undo step.
   */
  transaction(
    edits: (ctx: RuntimeContext) => Promise<void> | void,
    options?: {
      canUndo?: string | boolean;
      rethrowErrors?: boolean;
      onReverted?: (failed: readonly State.FailedCell[]) => void;
    },
  ) {
    return Task.create('State Transaction', async (ctx) => {
      const isNested = this.inTransaction;

      // if (!isNested) this.changedInTransaction = false;

      const snapshot = this._tree.asImmutable();
      const around = this.transactionFailures.at(-1);
      const failures = this.beginFailures();
      let restored = false;
      try {
        if (!isNested) this.behaviors.isUpdating.next(true);

        this.inTransaction = true;
        await edits(ctx);

        const failed = [...failures.untold, ...this.stillFailed(failures)];
        if (failed.length > 0) {
          restored = true;
          await this.runRevert(this.updateTree(snapshot), ctx);
          if (options?.onReverted) options.onReverted(failed);
          else if (around) around.untold.push(...failed);
        }
      } catch (e) {
        if (!restored) {
          restored = true;
          await this.runRevert(this.updateTree(snapshot), ctx);
          this.events.log.next(LogEntry.error('Error during state transaction, reverting'));
        }
        // (reverted: whoever catches it goes on, else the one around is reverted by it)
        if (isNested) throw e;

        if (options?.rethrowErrors) {
          throw e;
        } else {
          console.error(e);
        }
      } finally {
        this.transactionFailures.splice(this.transactionFailures.indexOf(failures), 1);
        if (!isNested) {
          this.inTransaction = false;
          this.events.changed.next({ state: this, inTransaction: false });
          this.behaviors.isUpdating.next(false);

          if (!restored) {
            if (!options?.canUndo) this.clearHistory();
            else if (!sameNodes(snapshot, this._tree.asImmutable(), failures.touched))
              this.addHistory(snapshot, typeof options.canUndo === 'string' ? options.canUndo : void 0);
          }
        }
      }
    });
  }

  private _inUpdate = false;
  private _updateOptions: Partial<State.UpdateOptions> | undefined;

  /** The options of the update that runs now, for who hears its events: they are its own, whatever else was asked for. */
  get updateOptions(): Readonly<Partial<State.UpdateOptions>> | undefined {
    return this._updateOptions;
  }
  /**
   * Determines whether the state is currently "inside" updateTree function.
   * This is different from "isUpdating" which wraps entire transactions.
   */
  get inUpdate() {
    return this._inUpdate;
  }

  /** Whether a `transaction` is open: it takes back what is done meanwhile when it fails. */
  get withinTransaction() {
    return this.inTransaction;
  }

  /** The cell whose transform runs now, if one does (one at a time): whom a read made meanwhile is for. */
  get evaluating(): StateObjectCell | undefined {
    return this.spine.current;
  }

  /**
   * Queues up a reconciliation of the existing state tree.
   *
   * If the tree is StateBuilder.To<T>, the corresponding StateObject is returned by the task.
   * @param tree Tree instance or a tree builder instance
   * @param doNotReportTiming Indicates whether to log timing of the individual transforms
   */
  updateTree<T extends StateObject>(
    tree: StateBuilder.To<T, any>,
    options?: Partial<State.UpdateOptions>,
  ): Task<StateObjectSelector<T>>;
  updateTree(tree: StateTree | StateBuilder, options?: Partial<State.UpdateOptions>): Task<void>;
  updateTree(tree: StateTree | StateBuilder, options?: Partial<State.UpdateOptions>): Task<any> {
    const params: UpdateParams = { tree, options, ownFailures: [] };
    return Task.create(
      'Update Tree',
      async (taskCtx) => {
        params.ownFailures = this.transactionFailures.slice();
        const removed = await this.updateQueue.enqueue(params);
        if (!removed) return;

        this._inUpdate = true;
        this._updateOptions = options;

        const snapshot = options?.canUndo ? this._tree.asImmutable() : void 0;
        let reverted = false;

        if (!this.inTransaction) this.behaviors.isUpdating.next(true);
        try {
          if (StateBuilder.is(tree)) {
            if (tree.editInfo.applied)
              throw new Error('This builder has already been applied. Create a new builder for further state updates');
            tree.editInfo.applied = true;
          }

          this.reverted = false;
          const ret =
            options && (options.revertIfAborted || options.revertOnError)
              ? await this._revertibleTreeUpdate(taskCtx, params, options)
              : await this._updateTree(taskCtx, params);
          reverted = this.reverted;

          if (!ret.cell) return;

          return new StateObjectSelector(ret.cell.transform.ref, this);
        } finally {
          this._inUpdate = false;
          this._updateOptions = undefined;
          this.updateQueue.handled(params);
          if (!this.inTransaction) {
            this.behaviors.isUpdating.next(false);
            if (!options?.canUndo) {
              if (!this.undoingHistory) this.clearHistory();
            } else if (!reverted) {
              this.addHistory(snapshot!, typeof options.canUndo === 'string' ? options.canUndo : void 0);
            }
          }
        }
      },
      () => {
        this.updateQueue.remove(params);
      },
    );
  }

  private reverted = false;
  private updateQueue = new AsyncQueue<UpdateParams>();
  private dependencyWaiters = new DependencyWaiters();

  private async _revertibleTreeUpdate(
    taskCtx: RuntimeContext,
    params: UpdateParams,
    options: Partial<State.UpdateOptions>,
  ) {
    const old = this.tree;
    const ret = await this._updateTree(taskCtx, params);
    const revert =
      ((ret.ctx.hadError || ret.ctx.wasAborted) && options.revertOnError) ||
      (ret.ctx.wasAborted && options.revertIfAborted);
    if (revert) {
      this.reverted = true;
      return await this.runRevert(
        Task.create('Revert', (ctx) => this._updateTree(ctx, { ...params, tree: old })),
        taskCtx,
      );
    }
    return ret;
  }

  private async _updateTree(taskCtx: RuntimeContext, params: UpdateParams) {
    let updated = false;
    const ctx = this.updateTreeAndCreateCtx(params, taskCtx);
    try {
      updated = await update(ctx);
      this.sayUnresolvedNames();
      if (StateBuilder.isTo(params.tree)) {
        const cell = this.select(params.tree.ref)[0];
        return { ctx, cell };
      }
      return { ctx };
    } finally {
      this.spine.current = undefined;

      if (updated) this.events.changed.next({ state: this, inTransaction: this.inTransaction });
    }
  }

  private updateTreeAndCreateCtx({ tree, options, ownFailures }: UpdateParams, taskCtx: RuntimeContext) {
    const _tree = (StateBuilder.is(tree) ? tree.getTree() : tree).asTransient();
    if (StateBuilder.is(tree)) this.carryFlagWrites(tree.editInfo, _tree);
    const oldTree = this._tree;
    this._tree = _tree;
    this.names = undefined;

    const ctx: UpdateContext = {
      parent: this,
      editInfo: StateBuilder.is(tree) ? tree.editInfo : void 0,

      errorFree: this.errorFree,
      dependencyWaiters: this.dependencyWaiters,
      transactionFailures: this.transactionFailures,
      ownFailures,
      failing: this.failing,
      flagLog: this.flagLog,
      orphans: void 0,
      taskCtx,
      oldTree,
      tree: _tree,
      cells: this.cells as Map<StateTransform.Ref, StateObjectCell>,
      spine: this.spine,

      results: [],

      options: { ...StateUpdateDefaultOptions, ...options },

      changed: false,
      hadError: false,
      wasAborted: false,
      newCurrent: void 0,

      getCellData: this.getDataFor,
      findRef: this.findRef,
    };

    this.errorFree = true;

    return ctx;
  }

  constructor(rootObject: StateObject, params: State.Params) {
    this._tree = StateTree.createEmpty(StateTransform.createRoot(params && params.rootState)).asTransient();
    const tree = this._tree;
    const root = tree.root;
    this.runTask = params.runTask;

    if (params?.historyCapacity !== void 0) this.historyCapacity = params.historyCapacity;

    (this.cells as Map<StateTransform.Ref, StateObjectCell>).set(root.ref, {
      parent: this,
      transform: root,
      sourceRef: void 0,
      obj: rootObject,
      status: 'ok',
      state: { ...root.state },
      errorText: void 0,
      params: {
        definition: {},
        values: {},
      },
      dependencies: { dependentBy: [], dependsOn: [] },
      cache: {},
    });

    this.globalContext = params && params.globalContext;
  }
}

namespace State {
  export interface Params {
    runTask<T>(task: Task<T>): Promise<T>;
    globalContext?: unknown;
    rootState?: StateTransform.State;
    historyCapacity?: number;
  }

  export function create(rootObject: StateObject, params: Params) {
    return new State(rootObject, params);
  }

  export type Cells = ReadonlyMap<StateTransform.Ref, StateObjectCell>;

  export type RefResolver = (state: State, ref: StateTransform.Ref) => StateObject | undefined;
  /** Name → node. Asked for once a pass, when some node names something. */
  export type IndexNames = (tree: StateTree) => Iterable<readonly [name: string, ref: StateTransform.Ref]>;

  export interface UnresolvedName {
    /** The node that names it. */
    readonly ref: Ref;
    readonly name: string;
    /** Nothing has it, or it is the node itself, a node made from it, or one that depends on it. */
    readonly why: 'none' | 'itself' | 'child' | 'cycle';
    readonly message: string;
  }

  export type Tree = StateTree;
  export type Builder = StateBuilder;

  export interface ObjectEvent {
    state: State;
    ref: Ref;
  }

  export namespace ObjectEvent {
    export function isCell(e: ObjectEvent, cell?: StateObjectCell) {
      return !!cell && e.ref === cell.transform.ref && e.state === cell.parent;
    }
  }

  /** A cell a transaction was reverted for: what it was called (its object's label, else its transformer's name). */
  export interface FailedCell {
    readonly ref: Ref;
    readonly label: string;
    readonly errorText: string;
  }

  export interface Snapshot {
    readonly tree: StateTree.Serialized;
  }

  export interface UpdateOptions {
    doNotLogTiming: boolean;
    doNotUpdateCurrent: boolean;
    revertIfAborted: boolean;
    revertOnError: boolean;
    canUndo: boolean | string;
    /** A cell that fails keeps its error, unprinted, and the rest stays: the transaction around is not reverted for it. */
    keepErrors?: boolean;
    /**
     * It makes a scene that others published (a MolViewSpec document's): who hears its events (`State.updateOptions`)
     * leaves its look as it was published.
     */
    isPublished?: boolean;
  }
}

const StateUpdateDefaultOptions: State.UpdateOptions = {
  doNotLogTiming: false,
  doNotUpdateCurrent: true,
  revertIfAborted: false,
  revertOnError: false,
  canUndo: false,
};

type Ref = StateTransform.Ref;

type UpdateParams = {
  tree: StateTree | StateBuilder;
  options?: Partial<State.UpdateOptions>;
  /** `UpdateContext.ownFailures` */
  ownFailures: readonly TransactionFailures[];
};

/** What failed while a transaction was open. */
interface TransactionFailures {
  /** In error before it, by an update that began before it, or kept (`keepErrors`): nothing it is reverted for. */
  readonly before: Set<Ref>;
  /** Failed in it, and what each was called. */
  readonly cells: Map<Ref, string>;
  /** Those one inside was reverted for with nobody told: this one is reverted for them too. */
  readonly untold: State.FailedCell[];
  /** A node the latest update in it made, edited or removed. */
  touched: Ref | undefined;
}

interface UpdateContext {
  parent: State;
  editInfo: StateBuilder.EditInfo | undefined;

  errorFree: boolean;
  dependencyWaiters: DependencyWaiters;
  /** `State.transactionFailures`, live. */
  transactionFailures: readonly TransactionFailures[];
  /** Those of the transactions open as this update was asked for: what fails in it is theirs, not a later one's. */
  ownFailures: readonly TransactionFailures[];
  /** `State.failing`, kept here. */
  failing: Set<Ref>;
  /** `State.flagLog`: deleted cells leave it. */
  flagLog: FlagLog;
  /** Cells whose dependency was deleted in this pass (`unlinkCell`): dependents, evaluated again. */
  orphans: StateObjectCell[] | undefined;
  taskCtx: RuntimeContext;
  oldTree: StateTree;
  tree: TransientTree;
  cells: Map<StateTransform.Ref, StateObjectCell>;
  spine: StateTreeSpine.Impl;

  results: UpdateNodeResult[];

  // suppress timing messages
  options: State.UpdateOptions;

  changed: boolean;
  hadError: boolean;
  wasAborted: boolean;
  newCurrent?: Ref;

  /**
   * Refs that are scheduled to be (re-)evaluated in this update pass:
   * the union of every `roots[i]` and its descendants, less those `doError`
   * cleared (below an error or a Null object). Used to distinguish
   * "dep not yet produced this pass" (defer + retry) from "dep can never
   * be produced this pass" (throw).
   */
  scheduled?: Set<Ref>;

  /**
   * Subtree roots that were skipped because at least one of their
   * dependencies hadn't been evaluated yet. Drained after the main loop
   * makes a fixpoint pass.
   */
  deferred?: Ref[];

  /**
   * Dependents of dependents (`addChained`), each the root of a subtree: evaluated only if what one depends on came out
   * changed. Kept until that is known. Dependencies.md §4.
   */
  chained?: Map<Ref, { readonly cell: StateObjectCell; readonly isForced: boolean }>;
  /** With `chained`: the refs of the subtrees of the pass's own roots (not of dependents). */
  ownRefs?: ReadonlySet<Ref>;
  /** The refs scheduled because of `chained`: the pass would not have waited for them otherwise. */
  chainScheduled?: Set<Ref>;
  /** With `chained` or dependents: the cells that came out changed in this pass (another object, the same one changed, none). */
  changedRefs?: Set<Ref>;

  /** The data of `ref`, for the node `reader`. */
  getCellData: (ref: string, reader: Ref) => any;
  /** `State.findRef` */
  findRef: (ref: string) => Ref | undefined;
  /** Cells on a cycle that a value closes: seen to once every cell of the pass is linked (`initCellStatus`). */
  onCycle?: StateObjectCell[];
}

async function update(ctx: UpdateContext) {
  // if only a single node was added/updated, we can skip potentially expensive diffing
  const fastTrack = !!(
    ctx.editInfo &&
    ctx.editInfo.count === 1 &&
    ctx.editInfo.lastUpdate &&
    ctx.editInfo.sourceTree === ctx.oldTree
  );
  // a builder on the current tree that moved no node, with the cells in line with that tree: the deletes of the
  // whole-tree diff are the subtrees it removed, the roots are among its edits (reconcile.md §2)
  const parent = ctx.parent as unknown as { cellsInSync: boolean };
  const cellsInSync = parent.cellsInSync;
  const edits = ctx.editInfo?.edits;
  const editsOnly = !fastTrack && cellsInSync && !!edits && !edits.moved && ctx.editInfo!.sourceTree === ctx.oldTree;
  // until this pass completes: a throw leaves cells behind the tree, which only the whole-tree diff finds
  parent.cellsInSync = false;

  let deletes: StateTransform.Ref[],
    deletedObjects: (StateObject | undefined)[] = [],
    roots: StateTransform.Ref[];

  if (fastTrack) {
    deletes = [];
    roots = [ctx.editInfo!.lastUpdate!];
  } else {
    // find all nodes that will definitely be deleted.
    // this is done in "post order", meaning that leaves will be deleted first.
    deletes = editsOnly
      ? findEditedDeletes(ctx.oldTree, ctx.tree, ctx.cells, edits!.removed)
      : findDeletes(ctx.oldTree, ctx.tree, ctx.cells);

    const current = ctx.parent.current;
    let hasCurrent = false;
    for (const d of deletes) {
      if (d === current) {
        hasCurrent = true;
        break;
      }
    }

    if (hasCurrent) {
      const newCurrent = findNewCurrent(ctx.oldTree, current, deletes, ctx.cells);
      ctx.parent.setCurrent(newCurrent);
    }

    for (let i = deletes.length - 1; i >= 0; i--) {
      const cell = ctx.cells.get(deletes[i]);
      if (cell) {
        dispose(cell.transform, cell.obj, cell?.transform.params, cell.cache, ctx.parent.globalContext);
      }
    }

    for (const d of deletes) {
      const cell = ctx.cells.get(d);
      if (cell) {
        cell.parent = void 0;
        unlinkCell(cell, ctx);
      }
      const obj = cell && cell.obj;
      ctx.cells.delete(d);
      ctx.flagLog.delete(d);
      ctx.failing.delete(d);
      deletedObjects.push(obj);
    }

    // Find roots where transform version changed or where nodes will be added.
    roots = editsOnly ? findEditedRoots(ctx.cells, ctx.tree, edits!.refs) : findUpdateRoots(ctx.cells, ctx.tree);
  }

  const touched = roots[0] ?? deletes[0];
  if (touched) for (const failures of ctx.transactionFailures) failures.touched = touched;

  // Init empty cells where not present
  // this is done in "pre order", meaning that "parents" will be created 1st.
  const init = initCells(ctx, roots);

  // Notify additions of new cells.
  for (const cell of init.added) {
    ctx.parent.events.cell.created.next({ state: ctx.parent, ref: cell.transform.ref, cell });
  }

  for (let i = 0; i < deletes.length; i++) {
    const d = deletes[i];
    const parent = ctx.oldTree.transforms.get(d).parent;
    ctx.parent.events.object.removed.next({ state: ctx.parent, ref: d, obj: deletedObjects[i] });
    ctx.parent.events.cell.removed.next({ state: ctx.parent, ref: d, parent: parent });
  }

  if (deletedObjects.length) deletedObjects = [];

  if (init.dependent) {
    for (const cell of init.dependent) {
      roots.push(cell.transform.ref);
    }
  }

  // Set status of cells that will be updated to 'pending', and collect the refs that will be (re-)evaluated this
  // pass so that `updateSubtree` can distinguish "dep not produced yet" (defer + retry) from "dep can never be
  // produced" (throw via resolveDependencies). One walk for both (perf-audit-2 03/P4).
  initCellStatus(ctx, roots);

  // Sequentially update all the subtrees.
  for (const root of roots) {
    await updateSubtree(ctx, root);
  }

  // Drain the deferred queue: nodes whose `dependsOn` cells weren't yet
  // evaluated when first visited get retried until either all succeed or
  // a full pass makes no forward progress (true deadlock / unresolvable).
  // Dependents of dependents are decided in the same rounds: each when all it depends on is done.
  if (ctx.deferred?.length || ctx.chained?.size) {
    while (ctx.deferred?.length || ctx.chained?.size) {
      const pending = ctx.deferred ?? [];
      ctx.deferred = [];
      let progress = false;
      for (let i = 0; i < pending.length; i++) {
        const ref = pending[i];
        // below one that waits as well: evaluated with it (`leaveOut`), or by itself if that one cannot be
        if (ctx.ownRefs && hasAncestor(ctx.tree, ref, (r) => pending.indexOf(r) > i || ctx.deferred!.includes(r))) {
          ctx.deferred.push(ref);
          continue;
        }
        const waits = ctx.cells.get(ref);
        if (ctx.ownRefs && waits && pendingBlockers(ctx, waits).length === 0) {
          leaveOut(ctx, ref, ctx.deferred);
          leaveOut(ctx, ref, pending, i + 1);
        }
        const before = ctx.deferred.length;
        await updateSubtree(ctx, ref);
        // Forward progress = this attempt did not re-defer the same ref.
        const reDeferred = ctx.deferred.length > before && ctx.deferred[ctx.deferred.length - 1] === ref;
        if (!reDeferred) progress = true;
      }
      if (ctx.chained && (await updateChained(ctx))) progress = true;
      if (!progress && (await updateStalled(ctx))) progress = true;
      if (!progress) {
        const stuck = ctx.deferred.map((r) => {
          const c = ctx.cells.get(r);
          if (!c) return r;
          const blockers = pendingBlockers(ctx, c).filter((b) => isMissing(ctx, ctx.cells.get(b)!));
          return `${r} (waiting on: ${blockers.length ? blockers.join(', ') : 'unknown'})`;
        });
        ctx.deferred = [];
        throw new Error(`Unresolved dependency: ${stuck.join('; ')}`);
      }
    }
  }

  // Sync cell states
  if (!ctx.editInfo) {
    syncNewStates(ctx);
  }

  let newCurrent: StateTransform.Ref | undefined = ctx.newCurrent;
  // Raise object updated events
  for (const update of ctx.results) {
    if (update.action === 'created') {
      ctx.parent.events.object.created.next({ state: ctx.parent, ref: update.ref, obj: update.obj! });
      if (!ctx.newCurrent) {
        const transform = ctx.tree.transforms.get(update.ref);
        if (!transform.state.isGhost && update.obj !== StateObject.Null) newCurrent = update.ref;
      }
    } else if (update.action === 'updated') {
      ctx.parent.events.object.updated.next({
        state: ctx.parent,
        ref: update.ref,
        action: 'in-place',
        obj: update.obj,
        oldData: update.oldData,
      });
    } else if (update.action === 'replaced') {
      ctx.parent.events.object.updated.next({
        state: ctx.parent,
        ref: update.ref,
        action: 'recreate',
        obj: update.obj,
        oldObj: update.oldObj,
      });
    }
  }

  if (newCurrent) {
    if (!ctx.options.doNotUpdateCurrent) ctx.parent.setCurrent(newCurrent);
  } else {
    // check if old current or its parent hasn't become null
    const current = ctx.parent.current;
    const currentCell = ctx.cells.get(current);
    if (
      currentCell &&
      (currentCell.obj === StateObject.Null ||
        (currentCell.status === 'error' && currentCell.errorText === ParentNullErrorText))
    ) {
      newCurrent = findNewCurrent(ctx.oldTree, current, [], ctx.cells);
      ctx.parent.setCurrent(newCurrent);
    }
  }

  // the fast track evaluates one subtree: the cells stay in line only if the tree changed nowhere else (a write to the
  // builder's tree directly is not counted) and they were before
  parent.cellsInSync = fastTrack ? cellsInSync && editsWithin(ctx.tree, edits, ctx.editInfo!.lastUpdate!) : true;

  return deletes.length > 0 || roots.length > 0 || ctx.changed;
}

/** whether every recorded edit is in the subtree of `root` (none removed) */
function editsWithin(tree: StateTree, edits: TransientTree.Edits | undefined, root: Ref) {
  if (!edits || edits.removed.length > 0) return false;
  for (const ref of edits.refs) {
    let t = tree.transforms.get(ref);
    while (t && t.ref !== root && t.ref !== StateTransform.RootRef) t = tree.transforms.get(t.parent);
    if (!t || t.ref !== root) return false;
  }
  return true;
}

/**
 * Whether both trees hold the same nodes: each the same object, at its place. `touched`, one that may differ, is looked
 * at first: the whole trees are walked only for edits that took themselves back.
 */
function sameNodes(a: StateTree, b: StateTree, touched: Ref | undefined) {
  if (a === b) return true;
  if (a.transforms.size !== b.transforms.size) return false;
  if (touched && a.transforms.get(touched) !== b.transforms.get(touched)) return false;
  const state = { a, isSame: true };
  StateTree.doPreOrder(b, b.root, state, sameNodesVisitor);
  return state.isSame;
}

function sameNodesVisitor(n: StateTransform, _: StateTree, s: { a: StateTree; isSame: boolean }) {
  if (s.isSame && s.a.transforms.get(n.ref) !== n) s.isSame = false;
  return s.isSame;
}

const StateFlags = ['isGhost', 'isLocked', 'isHidden', 'isCollapsed', 'hiddenParts'] as const;
type FlagLog = Map<Ref, { [K in (typeof StateFlags)[number]]?: { n: number; value: StateTransform.State[K] } }>;

function syncNewStatesVisitor(n: StateTransform, tree: StateTree, ctx: UpdateContext) {
  const cell = ctx.cells.get(n.ref);
  if (!cell) return;
  // Other tags on the same params (the version is the params'): the cell is not made again, it is found by the new ones.
  const isRetagged = !arrayEqual(cell.transform.tags, n.tags);
  if (isRetagged) {
    cell.transform = n;
    updateTag(cell.obj, n);
  }
  if (!StateTransform.syncState(cell.state, n.state) && !isRetagged) return;
  ctx.parent.events.cell.stateUpdated.next({ state: ctx.parent, ref: n.ref, cell });
}

function syncNewStates(ctx: UpdateContext) {
  StateTree.doPreOrder(ctx.tree, ctx.tree.root, ctx, syncNewStatesVisitor);
}

function setCellStatus(ctx: UpdateContext, ref: Ref, status: StateObjectCell.Status, errorText?: string) {
  const cell = ctx.cells.get(ref)!;
  const changed = cell.status !== status;
  cell.status = status;
  cell.errorText = errorText;
  if (status === 'error') ctx.failing.add(ref);
  else if (ctx.failing.size > 0) ctx.failing.delete(ref);
  if (changed) ctx.parent.events.cell.stateUpdated.next({ state: ctx.parent, ref, cell });
}

function initCellStatusVisitor(t: StateTransform, _: any, ctx: UpdateContext) {
  const cell = ctx.cells.get(t.ref)!;
  cell.transform = t;
  if (relinkCells(cell, ctx)) {
    // Edges changed (e.g. param update added/removed dependencies) —
    // re-verify there is no cycle.
    checkDependenciesCycle(cell, ctx, (ctx.onCycle ??= []));
  }
  setCellStatus(ctx, t.ref, 'pending');
  ctx.scheduled!.add(t.ref);
}

function initCellStatus(ctx: UpdateContext, roots: Ref[]) {
  ctx.scheduled ??= new Set<Ref>();
  for (const root of roots) {
    StateTree.doPreOrder(ctx.tree, ctx.tree.transforms.get(root), ctx, initCellStatusVisitor);
  }
  // (a cycle there may have been only with links from before the edit)
  for (const cell of ctx.onCycle?.splice(0) ?? []) checkDependenciesCycle(cell, ctx);
}

/** Removes a deleted cell from the dependency graph; the cells that depended on it wait for its ref again. */
function unlinkCell(cell: StateObjectCell, ctx: UpdateContext) {
  for (const other of cell.dependencies.dependsOn) {
    arraySetRemove(other.dependencies.dependentBy, cell);
  }
  const ref = cell.transform.ref;
  for (const by of cell.dependencies.dependentBy) {
    arraySetRemove(by.dependencies.dependsOn, cell);
    // a dependency derived from params is not removed with it (`TransientTree.remove` follows `dependsOn`)
    if (!by.parent) continue;
    ctx.dependencyWaiters.wait(by, ref);
    if (ctx.orphans) ctx.orphans.push(by);
    else ctx.orphans = [by];
  }
  ctx.dependencyWaiters.forget(cell);
}

type InitCellsCtx = { ctx: UpdateContext; visited: Set<Ref>; added: StateObjectCell[] };

function addCellsVisitor(transform: StateTransform, _: any, { ctx, added, visited }: InitCellsCtx) {
  visited.add(transform.ref);

  if (ctx.cells.has(transform.ref)) {
    return;
  }

  const cell: StateObjectCell = {
    parent: ctx.parent,
    transform,
    sourceRef: void 0,
    status: 'pending',
    state: { ...transform.state },
    errorText: void 0,
    params: void 0,
    dependencies: { dependentBy: [], dependsOn: [] },
    cache: void 0,
  };

  ctx.cells.set(transform.ref, cell);
  added.push(cell);
}

// type LinkCellsCtx = { ctx: UpdateContext, visited: Set<Ref>, dependent: UniqueArray<Ref, StateObjectCell> }

/**
 * Cells that depend on refs with no cell: a ref in the tree below a Null object or an error (nothing there is
 * evaluated), or a dependency deleted while its dependent stayed. `resolveDependencies` reports a waiting cell
 * unresolved, and `linkWaiting` links it once the ref has a cell (dependencies.md §3).
 */
class DependencyWaiters {
  private byRef = new Map<Ref, StateObjectCell[]>();
  private byCell = new Map<StateObjectCell, Ref[]>();
  /** The nodes that depend on something by a name that is no node's ref, or are refused one: seen to in every pass. */
  readonly byName = new Set<Ref>();
  /** The names (refs too) in a node's values that are no dependency of it, and why. */
  readonly refused = new Map<Ref, Map<string, State.UnresolvedName['why']>>();

  isWaiting(cell: StateObjectCell) {
    return this.byCell.size > 0 && this.byCell.has(cell);
  }

  /** The refs `cell` waits for. */
  of(cell: StateObjectCell): readonly Ref[] {
    return this.byCell.get(cell) ?? [];
  }

  isWaitingFor(cell: StateObjectCell, ref: Ref) {
    return this.byCell.size > 0 && (this.byCell.get(cell)?.indexOf(ref) ?? -1) >= 0;
  }

  wait(cell: StateObjectCell, ref: Ref) {
    const cells = this.byRef.get(ref);
    if (cells) arraySetAdd(cells, cell);
    else this.byRef.set(ref, [cell]);
    const refs = this.byCell.get(cell);
    if (refs) arraySetAdd(refs, ref);
    else this.byCell.set(cell, [ref]);
  }

  /** The cells that waited for `ref`, which no longer wait for it. */
  take(ref: Ref): StateObjectCell[] | undefined {
    const cells = this.byRef.get(ref);
    if (!cells) return void 0;
    this.byRef.delete(ref);
    for (const cell of cells) this.removeRef(cell, ref);
    return cells;
  }

  /** Stop waiting for the refs `cell` no longer depends on. */
  retain(cell: StateObjectCell, refs: ReadonlySet<Ref>) {
    const waited = this.byCell.get(cell);
    if (!waited) return;
    for (let i = waited.length - 1; i >= 0; i--) {
      const ref = waited[i];
      if (refs.has(ref)) continue;
      waited.splice(i, 1);
      this.removeCell(ref, cell);
    }
    if (waited.length === 0) this.byCell.delete(cell);
  }

  forget(cell: StateObjectCell) {
    this.byName.delete(cell.transform.ref);
    this.refused.delete(cell.transform.ref);
    const waited = this.byCell.get(cell);
    if (!waited) return;
    this.byCell.delete(cell);
    for (const ref of waited) this.removeCell(ref, cell);
  }

  /** What sets back who waits for what now. */
  save(): () => void {
    const byRef = new Map([...this.byRef].map(([ref, cells]) => [ref, cells.slice()]));
    const byCell = new Map([...this.byCell].map(([cell, refs]) => [cell, refs.slice()]));
    const byName = [...this.byName];
    const refused = [...this.refused].map(([ref, names]) => [ref, new Map(names)] as const);
    return () => {
      this.byName.clear();
      for (const ref of byName) this.byName.add(ref);
      this.refused.clear();
      for (const [ref, names] of refused) this.refused.set(ref, names);
      this.byRef = byRef;
      this.byCell = byCell;
    };
  }

  private removeRef(cell: StateObjectCell, ref: Ref) {
    const refs = this.byCell.get(cell);
    if (!refs) return;
    arraySetRemove(refs, ref);
    if (refs.length === 0) this.byCell.delete(cell);
  }

  private removeCell(ref: Ref, cell: StateObjectCell) {
    const cells = this.byRef.get(ref);
    if (!cells) return;
    arraySetRemove(cells, cell);
    if (cells.length === 0) this.byRef.delete(ref);
  }
}

/** Links `target` to the cell of `ref`, or makes it wait for one (`DependencyWaiters`). Returns `true` if it linked. */
function linkDependency(target: StateObjectCell, ref: Ref, ctx: UpdateContext) {
  const cell = ctx.cells.get(ref);
  if (!cell) {
    ctx.dependencyWaiters.wait(target, ref);
    return false;
  }
  arraySetAdd(target.dependencies.dependsOn, cell);
  arraySetAdd(cell.dependencies.dependentBy, target);
  return true;
}

/** Links the cells that waited for the new `cell` (`DependencyWaiters`); they are its dependents now. */
function linkWaiting(cell: StateObjectCell, ctx: UpdateContext, linked: StateObjectCell[]) {
  const waiting = ctx.dependencyWaiters.take(cell.transform.ref);
  if (!waiting) return;
  for (const w of waiting) {
    arraySetAdd(w.dependencies.dependsOn, cell);
    arraySetAdd(cell.dependencies.dependentBy, w);
    linked.push(w);
  }
}

/** A node and its decorators, the last one last (of siblings, the last sibling). */
function withDecorators(tree: TransientTree, ref: Ref): Ref[] {
  const out = [ref];
  for (let next: Ref | undefined = ref; next !== void 0; ) {
    const at: Ref = next;
    next = void 0;
    // (a node may have others beside its decorator: what was applied to it by its own ref)
    tree.children.get(at)?.forEach((c) => {
      if (tree.transforms.get(c)?.transformer.definition.isDecorator) next = c;
    });
    if (next !== void 0) out.push(next);
  }
  return out;
}

/**
 * The nodes a transform depends on (`getEffectiveDependsOn`), found as the data its params name is (`State.findRef`).
 * What is found nowhere: a ref its author gave stays (an error, or waited for). One in a param's value is refused where
 * it is found nowhere, is the node itself or in its subtree, or closes a cycle (`refuseOnCycle`): the value says so when
 * it is read.
 */
function dependencyRefs(t: StateTransform, ctx: UpdateContext): Ref[] {
  const refs = StateTransform.getEffectiveDependsOn(t);
  const { byName, refused } = ctx.dependencyWaiters;
  if (refs.length === 0) {
    byName.delete(t.ref);
    refused.delete(t.ref);
    return refs;
  }
  const before = refused.get(t.ref);
  let now: Map<string, State.UnresolvedName['why']> | undefined;
  let given: Ref[] | undefined;
  let hasNames = false;
  const out: Ref[] = [];
  for (const name of refs) {
    const ref = ctx.findRef(name);
    if (ref !== name) hasNames = true;
    let why: State.UnresolvedName['why'] | undefined;
    if (ref === void 0) why = 'none';
    else if (ref === t.ref) why = 'itself';
    else if (before?.get(name) === 'cycle') why = 'cycle';
    else if (hasAncestor(ctx.tree, ref, (r) => r === t.ref)) why = 'child';
    if (why && !(given ??= StateTransform.getGivenDependsOn(t)).includes(name)) (now ??= new Map()).set(name, why);
    else if (ref !== t.ref && ref !== StateTransform.RootRef) arraySetAdd(out, ref ?? name);
  }
  if (now) refused.set(t.ref, now);
  else refused.delete(t.ref);
  if (hasNames || now) byName.add(t.ref);
  else byName.delete(t.ref);
  return out;
}

/** The nodes a transform is linked to because its author gave them, not those in its values. */
function givenRefs(t: StateTransform, ctx: UpdateContext): Set<Ref> {
  const out = new Set<Ref>();
  for (const name of StateTransform.getGivenDependsOn(t)) for (const r of nodesOf(t, name, ctx)) out.add(r);
  return out;
}

/** The nodes `name` links `t` to: with `followsDecorators`, the decorators too. */
function nodesOf(t: StateTransform, name: string, ctx: UpdateContext): Ref[] {
  const ref = ctx.findRef(name);
  if (ref === void 0) return [name];
  return t.transformer.definition.followsDecorators ? withDecorators(ctx.tree, ref) : [ref];
}

/** Whether `cell` is linked to what it depends on now, or waits for it. */
function isLinked(cell: StateObjectCell, ctx: UpdateContext) {
  for (const [name, why] of ctx.dependencyWaiters.refused.get(cell.transform.ref) ?? []) {
    if (why !== 'cycle') continue;
    if (!nodesOf(cell.transform, name, ctx).some((r) => isDependent(ctx.cells.get(r), cell))) return false;
  }
  const linked = cell.dependencies.dependsOn.map((d) => d.transform.ref);
  for (const ref of ctx.dependencyWaiters.of(cell)) linked.push(ref);
  const refs = linkedRefs(cell.transform, ctx);
  // (one given that is no node's failed the update that named it: left as that one left it)
  if (refs.some((ref) => !ctx.tree.transforms.has(ref) && !linked.includes(ref))) return true;
  return refs.length === linked.length && refs.every((ref) => linked.includes(ref));
}

/** Whether `cell` depends on `on`, through others too. */
function isDependent(cell: StateObjectCell | undefined, on: StateObjectCell) {
  const seen = new Set(cell ? [cell] : []);
  for (const c of seen) {
    if (c === on) return true;
    for (const d of c.dependencies.dependsOn) seen.add(d);
  }
  return false;
}

/**
 * The refs a transform is linked to: those it depends on, and the cells of their decorators (`followsDecorators`). A
 * decorator with no cell is not waited for: the node it is under has none either, or is Null.
 */
function linkedRefs(t: StateTransform, ctx: UpdateContext): Ref[] {
  const refs = dependencyRefs(t, ctx);
  if (refs.length === 0 || !t.transformer.definition.followsDecorators) return refs;
  const out: Ref[] = [];
  for (const ref of refs) {
    for (const r of withDecorators(ctx.tree, ref)) if (r === ref || ctx.cells.has(r)) arraySetAdd(out, r);
  }
  return out;
}

function linkCells(target: StateObjectCell, ctx: UpdateContext) {
  const effective = linkedRefs(target.transform, ctx);
  if (effective.length === 0) return;

  for (const ref of effective) {
    const t = ctx.tree.transforms.get(ref);
    if (!t) {
      throw new Error(`Cannot depend on a non-existent transform.`);
    }
    linkDependency(target, ref, ctx);
  }
}

/** Links newly added cells, and the cells that waited for them (returned), and checks for cycles. */
function linkAdded(ctx: UpdateContext, added: StateObjectCell[]) {
  const waited: StateObjectCell[] = [];
  for (const cell of added) {
    linkCells(cell, ctx);
  }
  for (const cell of added) {
    linkWaiting(cell, ctx, waited);
  }

  // Cycle detection over the dependency cross-edges of newly added cells.
  // Parent/child is already a tree, so cycles can only enter via dependsOn.
  for (const cell of added) {
    checkDependenciesCycle(cell, ctx);
  }
  for (const cell of waited) {
    checkDependenciesCycle(cell, ctx);
  }
  return waited;
}

/**
 * Diff the current outgoing dependency edges of `target` against the effective
 * set derived from its (possibly updated) transform. Unlinks stale edges and
 * links new ones so the dependency graph reflects param changes. Idempotent
 * when nothing has changed. Returns `true` if any edge was added or removed.
 */
function relinkCells(target: StateObjectCell, ctx: UpdateContext): boolean {
  // (what closed a cycle may not any more)
  ctx.dependencyWaiters.refused.delete(target.transform.ref);
  const effective = linkedRefs(target.transform, ctx);
  const current = target.dependencies.dependsOn;

  // Fast path: same number and all current refs are still in effective (and it waits for none).
  if (current.length === effective.length && !ctx.dependencyWaiters.isWaiting(target)) {
    // a set only pays off for many dependencies; most cells have a few
    const effectiveSet = effective.length > 8 ? new Set(effective) : undefined;
    let same = true;
    for (const c of current) {
      if (effectiveSet ? !effectiveSet.has(c.transform.ref) : effective.indexOf(c.transform.ref) < 0) {
        same = false;
        break;
      }
    }
    if (same) return false;
  }

  const desired = new Set(effective);
  let changed = false;
  ctx.dependencyWaiters.retain(target, desired);

  // Remove stale outgoing edges.
  for (let i = current.length - 1; i >= 0; i--) {
    const dep = current[i];
    if (!desired.has(dep.transform.ref)) {
      current.splice(i, 1);
      arraySetRemove(dep.dependencies.dependentBy, target);
      changed = true;
    }
  }

  // Add new outgoing edges.
  const have = new Set(current.map((c) => c.transform.ref));
  for (const ref of effective) {
    if (have.has(ref)) continue;
    const t = ctx.tree.transforms.get(ref);
    if (!t) {
      // a deleted dependency it waits for: still unresolved
      if (ctx.dependencyWaiters.isWaitingFor(target, ref)) continue;
      throw new Error(`Cannot depend on a non-existent transform.`);
    }
    if (linkDependency(target, ref, ctx)) changed = true;
  }

  return changed;
}

/**
 * Detect a cycle in the `dependsOn` graph reachable from `start`.
 *
 * Iterative DFS, returning the closed cycle path (first occurrence of the
 * repeated ref appended at the end) or `undefined` if none. Operates on the
 * already-linked cell graph; safe to call after `linkCells` / `relinkCells`.
 */
function detectDependenciesCycle(start: StateObjectCell): StateTransform.Ref[] | undefined {
  if (start.dependencies.dependsOn.length === 0) return void 0;
  const stack: { cell: StateObjectCell; idx: number }[] = [{ cell: start, idx: 0 }];
  const onPath = new Set<StateTransform.Ref>([start.transform.ref]);
  const fully = new Set<StateTransform.Ref>();

  while (stack.length > 0) {
    const top = stack[stack.length - 1];
    const deps = top.cell.dependencies.dependsOn;
    if (top.idx >= deps.length) {
      onPath.delete(top.cell.transform.ref);
      fully.add(top.cell.transform.ref);
      stack.pop();
      continue;
    }
    const next = deps[top.idx++];
    const ref = next.transform.ref;
    if (fully.has(ref)) continue;
    if (onPath.has(ref)) {
      const path: StateTransform.Ref[] = [];
      let started = false;
      for (const s of stack) {
        if (started || s.cell.transform.ref === ref) {
          started = true;
          path.push(s.cell.transform.ref);
        }
      }
      path.push(ref);
      return path;
    }
    onPath.add(ref);
    stack.push({ cell: next, idx: 0 });
  }
  return void 0;
}

/**
 * A cycle of dependencies that were given is a mistake in the edit: the update throws. One that a value closes is not:
 * the first node on it, from `cell`, that names the next in a value is refused it. `later`: such cells are put there.
 */
function checkDependenciesCycle(cell: StateObjectCell, ctx: UpdateContext, later?: StateObjectCell[]) {
  for (;;) {
    const cycle = detectDependenciesCycle(cell);
    if (!cycle) return;
    const path = cycle.slice(0, -1);
    const start = Math.max(0, path.indexOf(cell.transform.ref));
    const at = (i: number) => path[(start + i) % path.length];
    const closing = path.findIndex((_, i) => !givenRefs(ctx.cells.get(at(i))!.transform, ctx).has(at(i + 1)));
    if (closing < 0) throw new StateTreeCycleError(cycle);
    if (later) {
      later.push(cell);
      return;
    }
    refuseOnCycle(ctx.cells.get(at(closing))!, at(closing + 1), ctx);
  }
}

/** Unlinks `cell` from `on`, which it names in a value. */
function refuseOnCycle(cell: StateObjectCell, on: Ref, ctx: UpdateContext) {
  const { transform } = cell;
  const { byName, refused } = ctx.dependencyWaiters;
  const names = refused.get(transform.ref) ?? new Map<string, State.UnresolvedName['why']>();
  for (const name of StateTransform.getEffectiveDependsOn(transform))
    if (nodesOf(transform, name, ctx).includes(on)) names.set(name, 'cycle');
  refused.set(transform.ref, names);
  byName.add(transform.ref);
  const keep = linkedRefs(transform, ctx);
  for (const dep of [...cell.dependencies.dependsOn]) {
    // (`on` itself, though a link from before the edit: whoever is unlinked here is off the cycle)
    if (dep.transform.ref !== on && keep.includes(dep.transform.ref)) continue;
    arraySetRemove(cell.dependencies.dependsOn, dep);
    arraySetRemove(dep.dependencies.dependentBy, cell);
  }
}

/** The nodes that name something (`byName`), not of `visited`, whose names are not what they are linked to any more. */
function relinkByName(ctx: UpdateContext, visited: ReadonlySet<Ref>): Iterable<StateObjectCell> {
  const { byName, refused } = ctx.dependencyWaiters;
  const relinked = new Set<StateObjectCell>();
  if (byName.size === 0) return relinked;
  const relink = (cell: StateObjectCell) => {
    cell.transform = ctx.tree.transforms.get(cell.transform.ref);
    if (relinkCells(cell, ctx)) checkDependenciesCycle(cell, ctx);
  };
  const isOnCycle = (ref: Ref) => [...(refused.get(ref)?.values() ?? [])].includes('cycle');
  const hasCycle = [...byName].some(isOnCycle);
  // whether a cycle is still one: seen on the links as edited
  if (hasCycle) for (const ref of visited) relink(ctx.cells.get(ref)!);
  for (let again = true; again; ) {
    again = false;
    for (const ref of [...byName]) {
      const cell = ctx.cells.get(ref);
      if (!cell || visited.has(ref) || relinked.has(cell) || isLinked(cell, ctx)) continue;
      // (else with what is scheduled, in its order: `initCellStatus`)
      if (hasCycle) relink(cell);
      relinked.add(cell);
      again = hasCycle;
    }
  }
  return relinked;
}

function initCells(ctx: UpdateContext, roots: Ref[]) {
  const initCtx: InitCellsCtx = { ctx, visited: new Set(), added: [] };

  // Add new cells
  for (const root of roots) {
    StateTree.doPreOrder(ctx.tree, ctx.tree.transforms.get(root), initCtx, addCellsVisitor);
  }

  linkAdded(ctx, initCtx.added);

  let dependent: UniqueArray<Ref, StateObjectCell>;

  // Find dependent cells
  initCtx.visited.forEach((ref) => {
    const cell = ctx.cells.get(ref)!;
    for (const by of cell.dependencies.dependentBy) {
      if (initCtx.visited.has(by.transform.ref)) continue;

      if (!dependent) dependent = UniqueArray.create();
      UniqueArray.add(dependent, by.transform.ref, by);
    }
  });

  // What followed the decorators of a node to their end, where a new one is after it: linked to that one next
  // (`initCellStatus`)
  for (const { transform } of initCtx.added) {
    if (!transform.transformer.definition.isDecorator) continue;
    for (const by of ctx.cells.get(transform.parent)?.dependencies.dependentBy ?? []) {
      if (!by.transform.transformer.definition.followsDecorators || initCtx.visited.has(by.transform.ref)) continue;
      if (!dependent!) dependent = UniqueArray.create();
      UniqueArray.add(dependent, by.transform.ref, by);
    }
  }

  // The cells whose dependency was deleted: their objects were made from it
  if (ctx.orphans) {
    for (const cell of ctx.orphans) {
      // deleted after it was left (later in the deletes), or in the subtrees above already
      if (ctx.cells.get(cell.transform.ref) !== cell || initCtx.visited.has(cell.transform.ref)) continue;
      if (!dependent!) dependent = UniqueArray.create();
      UniqueArray.add(dependent, cell.transform.ref, cell);
    }
  }

  // A name that is another node's now, or no node's any more, or closes a cycle no more
  for (const cell of relinkByName(ctx, initCtx.visited)) {
    if (!dependent!) dependent = UniqueArray.create();
    UniqueArray.add(dependent, cell.transform.ref, cell);
  }

  // TODO: check if dependent cells are all "proper roots"

  // The subtrees of the dependents need cells too: a dependent below a Null object (where the diff does not descend)
  // can have children with none. A cell that waited for one of those is a dependent as well (reconcile.md §4).
  if (dependent!) {
    const depCtx: InitCellsCtx = { ctx, visited: new Set(), added: [] };
    for (let i = 0; i < dependent.array.length; i++) {
      const start = depCtx.added.length;
      const root = ctx.tree.transforms.get(dependent.array[i].transform.ref);
      StateTree.doPreOrder(ctx.tree, root, depCtx, addCellsVisitor);
      for (const w of linkAdded(ctx, depCtx.added.slice(start))) {
        if (!depCtx.visited.has(w.transform.ref) && !initCtx.visited.has(w.transform.ref))
          UniqueArray.add(dependent, w.transform.ref, w);
      }
    }
    addChained(ctx, initCtx.visited, depCtx);
    for (const cell of depCtx.added) initCtx.added.push(cell);
  }

  return { added: initCtx.added, dependent: dependent! ? dependent!.array : void 0 };
}

/**
 * The dependents of the dependents (`of.visited`: these and their subtrees), and theirs: into `ctx.chained`, to be
 * evaluated each after what it depends on, if that came out changed. `own`: the refs of the pass's own roots' subtrees.
 */
function addChained(ctx: UpdateContext, own: ReadonlySet<Ref>, of: InitCellsCtx) {
  const chained: NonNullable<UpdateContext['chained']> = new Map();
  /** What may be evaluated: a set grows while it is walked. */
  const may: InitCellsCtx = { ctx, visited: new Set(of.visited), added: of.added };
  const nAdded = of.added.length;
  let links: ReturnType<typeof saveLinks> | undefined;
  const add = (cell: StateObjectCell) => {
    const { ref, parent } = cell.transform;
    if (own.has(ref) || of.visited.has(ref) || chained.has(ref)) return;
    // (nothing below a node without an object is evaluated, but with one above it)
    const above = ctx.cells.get(parent)?.obj;
    if (!above || above === StateObject.Null) return;
    const start = may.added.length;
    StateTree.doPreOrder(ctx.tree, ctx.tree.transforms.get(ref), may, addCellsVisitor);
    const added = may.added.slice(start);
    // (cells made here are evaluated in this pass)
    chained.set(ref, { cell, isForced: added.length > 0 });
    if (added.length === 0) return;
    links ??= saveLinks(ctx);
    for (const waited of linkAdded(ctx, added)) add(waited);
  };
  try {
    for (const ref of may.visited) for (const by of [...ctx.cells.get(ref)!.dependencies.dependentBy]) add(by);
    if (chained.size > 0) {
      for (const ref of may.visited) {
        const cell = ctx.cells.get(ref)!;
        if (of.visited.has(ref) || !cell.transform.transformer.definition.followsDecorators) continue;
        const linked = linkedRefs(cell.transform, ctx);
        const { dependsOn } = cell.dependencies;
        if (linked.length === dependsOn.length && dependsOn.every((d) => linked.includes(d.transform.ref))) continue;
        links ??= saveLinks(ctx);
        if (relinkCells(cell, ctx)) checkDependenciesCycle(cell, ctx);
      }
    }
  } catch {
    // A mistake in what this pass was not asked to evaluate (a cycle, a dependency that is not there): left as it was
    for (const { transform } of of.added.splice(nAdded)) ctx.cells.delete(transform.ref);
    links?.restore();
    return;
  }
  ctx.ownRefs = own;
  ctx.changedRefs = new Set();
  if (chained.size > 0) ctx.chained = chained;
}

/** The dependencies of every cell, to be set back. */
function saveLinks(ctx: UpdateContext) {
  const cells = [...ctx.cells.values()].map(({ dependencies: { dependsOn, dependentBy } }) => ({
    dependsOn,
    dependentBy,
    was: [dependsOn.slice(), dependentBy.slice()],
  }));
  const setWaiters = ctx.dependencyWaiters.save();
  return {
    restore() {
      for (const { dependsOn, dependentBy, was } of cells) {
        dependsOn.splice(0, dependsOn.length, ...was[0]);
        dependentBy.splice(0, dependentBy.length, ...was[1]);
      }
      setWaiters();
    },
  };
}

function findNewCurrent(tree: StateTree, start: Ref, deletes: Ref[], cells: Map<Ref, StateObjectCell>) {
  const deleteSet = new Set(deletes);
  return _findNewCurrent(tree, start, deleteSet, cells);
}

function _findNewCurrent(tree: StateTree, ref: Ref, deletes: Set<Ref>, cells: Map<Ref, StateObjectCell>): Ref {
  if (ref === StateTransform.RootRef) return ref;

  const node = tree.transforms.get(ref)!;
  const siblings = tree.children.get(node.parent)!.values();

  let prevCandidate: Ref | undefined = void 0,
    seenRef = false;

  while (true) {
    const s = siblings.next();
    if (s.done) break;

    if (deletes.has(s.value)) continue;
    const cell = cells.get(s.value);
    if (!cell || cell.status === 'error' || cell.obj === StateObject.Null) {
      continue;
    }

    const t = tree.transforms.get(s.value);
    if (t.state.isGhost) continue;
    if (s.value === ref) {
      seenRef = true;
      if (!deletes.has(ref)) prevCandidate = ref;
      continue;
    }

    if (seenRef) return t.ref;

    prevCandidate = t.ref;
  }

  if (prevCandidate) return prevCandidate;
  return _findNewCurrent(tree, node.parent, deletes, cells);
}

/** Set status and error text of the cell. Remove all existing objects in the subtree. */
function doError(ctx: UpdateContext, ref: Ref, errorObject: any | undefined, silent: boolean) {
  if (!silent) {
    ctx.hadError = true;
    (ctx.parent as any as { errorFree: boolean }).errorFree = false;
  }

  const cell = ctx.cells.get(ref)!;
  // it will not produce an object this pass: what depends on it is not deferred for it (`pendingBlockers`)
  ctx.scheduled?.delete(ref);

  if (errorObject) {
    ctx.wasAborted = ctx.wasAborted || Task.isAbort(errorObject);
    const message = '' + errorObject;
    for (const failures of ctx.transactionFailures) {
      if (!ctx.ownFailures.includes(failures)) failures.before.add(ref);
      else if (ctx.options.keepErrors) {
        // (as one in error before: made again under an edited parent, it fails again)
        failures.cells.delete(ref);
        failures.before.add(ref);
      } else if (!failures.before.has(ref))
        failures.cells.set(ref, cell.obj?.label || cell.transform.transformer.definition.display.name);
    }
    setCellStatus(ctx, ref, 'error', message);
    // (an abort is nobody's failure: the cell says it, the log does not)
    if (!silent && !Task.isAbort(errorObject))
      ctx.parent.events.log.next({ type: 'error', timestamp: new Date(), message });
  } else {
    cell.params = void 0;
  }

  if (cell.obj) {
    const obj = cell.obj;
    ctx.changedRefs?.add(ref);
    cell.obj = void 0;
    cell.cache = void 0;
    ctx.parent.events.object.removed.next({ state: ctx.parent, ref, obj });
  }

  // remove the objects in the child nodes if they exist
  const children = ctx.tree.children.get(ref).values();
  while (true) {
    const next = children.next();
    if (next.done) return;
    doError(ctx, next.value, void 0, silent);
  }
}

/**
 * A cell below a Null object (reconcile.md §5): cleared (its object removed, no params) and `ok`, its subtree the same.
 * Why not `doError`'s silent clear: it never reset the `pending` the pass marked the cell with, and `pending` says "this
 * pass will produce it": nothing will. No object, not a Null one: a dependent reads a missing dependency as
 * unresolved, and a Null object would reach it as a value.
 */
function doNull(ctx: UpdateContext, ref: Ref) {
  const cell = ctx.cells.get(ref)!;
  ctx.scheduled?.delete(ref);
  cell.params = void 0;
  if (cell.obj) {
    const obj = cell.obj;
    ctx.changedRefs?.add(ref);
    cell.obj = void 0;
    cell.cache = void 0;
    ctx.parent.events.object.removed.next({ state: ctx.parent, ref, obj });
  }
  if (cell.status !== 'ok' || cell.errorText) setCellStatus(ctx, ref, 'ok');
  const children = ctx.tree.children.get(ref).values();
  while (true) {
    const next = children.next();
    if (next.done) return;
    doNull(ctx, next.value);
  }
}

type UpdateNodeResult =
  | { ref: Ref; action: 'created'; obj: StateObject }
  | { ref: Ref; action: 'updated'; oldData?: any; obj: StateObject }
  | { ref: Ref; action: 'replaced'; oldObj?: StateObject; obj: StateObject }
  | { action: 'none' };

const ParentNullErrorText = 'Parent is null';

/**
 * Refs that `cell` depends on which are scheduled for evaluation in this
 * pass and not evaluated yet (still 'pending', with no object).
 * An empty result means deps are either ready, evaluated without an object
 * (in error, or below a Null object), or out-of-scope — in any of those cases
 * the cell should proceed (and may throw at `resolveDependencies` time if the
 * dep is genuinely missing). dependencies.md §4.
 */
function pendingBlockers(ctx: UpdateContext, cell: StateObjectCell): Ref[] {
  const blockers: Ref[] = [];
  const scheduled = ctx.scheduled;
  if (!scheduled) return blockers;
  for (const dep of cell.dependencies.dependsOn) {
    if (ctx.ownRefs && isUndecided(ctx, dep.transform.ref)) {
      blockers.push(dep.transform.ref);
      continue;
    }
    // (with an object from before: waited for where it is or follows a dependent; two of the pass's own subtrees are
    // evaluated in their order)
    if (dep.obj && !isLate(ctx, cell, dep)) continue;
    // evaluated this pass and left without an object: waiting would not change that
    if (dep.status !== 'pending') continue;
    if (!scheduled.has(dep.transform.ref)) continue;
    blockers.push(dep.transform.ref);
  }
  return blockers;
}

/** Whether `is` holds for a node above `ref`. */
function hasAncestor(tree: StateTree, ref: Ref, is: (ref: Ref) => boolean): boolean {
  for (let t = tree.transforms.get(ref); t && t.ref !== StateTransform.RootRef; t = tree.transforms.get(t.parent))
    if (t.ref !== ref && is(t.ref)) return true;
  return false;
}

/** Whether `ref` is in the subtree of a dependent of a dependent that may be evaluated yet. */
function isUndecided(ctx: UpdateContext, ref: Ref): boolean {
  const { chained } = ctx;
  return !!chained?.size && (chained.has(ref) || hasAncestor(ctx.tree, ref, (r) => chained.has(r)));
}

/** Whether `dep`, which has an object from before the pass, is one `cell` waits for if it is to be evaluated yet. */
function isLate(ctx: UpdateContext, cell: StateObjectCell, dep: StateObjectCell): boolean {
  const { ownRefs, deferred } = ctx;
  if (!ownRefs) return false;
  const { ref } = dep.transform;
  if (!ownRefs.has(cell.transform.ref) || !ownRefs.has(ref)) return true;
  // both of the pass's own: only what was put off itself
  return !!deferred?.length && (deferred.includes(ref) || hasAncestor(ctx.tree, ref, (r) => deferred.includes(r)));
}

/** Evaluates the dependents of dependents whose dependencies are done, those with a changed one. `true`: some decided. */
async function updateChained(ctx: UpdateContext): Promise<boolean> {
  let progress = false;
  for (const [ref, { cell, isForced }] of ctx.chained!) {
    // (inside another evaluated meanwhile, or inside one not decided yet, which may evaluate it)
    if (!ctx.chained!.has(ref) || isUndecided(ctx, cell.transform.parent)) continue;
    if (pendingBlockers(ctx, cell).length > 0) continue;
    ctx.chained!.delete(ref);
    progress = true;
    if (isForced || cell.dependencies.dependsOn.some((d) => ctx.changedRefs!.has(d.transform.ref)))
      await updateChainedSubtree(ctx, ref);
  }
  return progress;
}

async function updateChainedSubtree(ctx: UpdateContext, root: Ref, isStalled = false) {
  ctx.chainScheduled ??= new Set();
  StateTree.doPreOrder(ctx.tree, ctx.tree.transforms.get(root), ctx, (t, _, { chained, chainScheduled, scheduled }) => {
    // (evaluated with it)
    chained!.delete(t.ref);
    if (!scheduled!.has(t.ref)) chainScheduled!.add(t.ref);
  });
  if (ctx.deferred) leaveOut(ctx, root, ctx.deferred);
  initCellStatus(ctx, [root]);
  await updateSubtree(ctx, root, isStalled);
}

/** Takes what is in the subtree of `root`, about to be evaluated, out of `refs` (from `start` on). */
function leaveOut(ctx: UpdateContext, root: Ref, refs: Ref[], start = 0) {
  for (let i = refs.length - 1; i >= start; i--)
    if (refs[i] === root || hasAncestor(ctx.tree, refs[i], (r) => r === root)) refs.splice(i, 1);
}

/**
 * Nothing can go on: subtrees that need each other (cells do not: that is a cycle). One that waits only because of the
 * order dependents of dependents ask for is evaluated with what there is, an object from before or none (its own
 * error). `false`: there is none, each waits for a node this pass was to make anyway.
 */
async function updateStalled(ctx: UpdateContext): Promise<boolean> {
  // first what the chain has waiting, then what names one that waits for it: its value says it is not there
  for (const isByValue of [false, true]) {
    if (!isByValue && !ctx.ownRefs) continue;
    const isReady = (ref: Ref) => {
      const cell = ctx.cells.get(ref);
      if (!cell) return false;
      const missing = cell.dependencies.dependsOn.filter((dep) => isMissing(ctx, dep));
      // (one inside its own subtree comes after it, whatever it waits for)
      if (!isByValue) return missing.every((dep) => hasAncestor(ctx.tree, dep.transform.ref, (r) => r === ref));
      const given = givenRefs(cell.transform, ctx);
      return missing.length > 0 && missing.every((dep) => !given.has(dep.transform.ref));
    };
    const say = (ref: Ref) => {
      if (!isByValue) return;
      const label = ctx.cells.get(ref)!.transform.transformer.definition.display.name;
      ctx.parent.events.log.next(LogEntry.warning(`${label} and what it names wait for each other: made without it`));
    };
    const ref = ctx.deferred!.find(isReady);
    if (ref !== void 0) {
      say(ref);
      leaveOut(ctx, ref, ctx.deferred!);
      await updateSubtree(ctx, ref, true);
      return true;
    }
    for (const ref of ctx.chained?.keys() ?? []) {
      if (!isReady(ref)) continue;
      say(ref);
      await updateChainedSubtree(ctx, ref, true);
      return true;
    }
  }
  return false;
}

/** Whether `dep` has no object and is to get one in this pass, whatever comes of the dependents of dependents. */
const isMissing = (ctx: UpdateContext, dep: StateObjectCell) =>
  !dep.obj &&
  dep.status === 'pending' &&
  ctx.scheduled!.has(dep.transform.ref) &&
  !ctx.chainScheduled?.has(dep.transform.ref);

/** `isStalled`: evaluated with what there is (`updateStalled`). */
async function updateSubtree(ctx: UpdateContext, root: Ref, isStalled = false) {
  const cell = ctx.cells.get(root);
  // inside a subtree that may be evaluated yet: with it, or by itself once that is known
  if (!isStalled && cell && isUndecided(ctx, cell.transform.parent)) {
    (ctx.deferred ??= []).push(root);
    return;
  }
  if (!isStalled && cell && cell.dependencies.dependsOn.length > 0) {
    const blockers = pendingBlockers(ctx, cell);
    if (blockers.length > 0) {
      // A dependency hasn't been produced yet this pass — defer this
      // subtree and retry after other roots have run. Children will be
      // visited when the deferred re-attempt succeeds.
      if (!ctx.deferred) ctx.deferred = [];
      ctx.deferred.push(root);
      return;
    }
  }

  setCellStatus(ctx, root, 'processing');

  let isNull = false;
  try {
    const start = now();
    const update = await updateNode(ctx, root);
    const time = now() - start;

    if (update.action !== 'none') {
      ctx.changed = true;
      ctx.changedRefs?.add(root);
    }

    setCellStatus(ctx, root, 'ok');
    ctx.results.push(update);
    if (update.action === 'created') {
      isNull = update.obj === StateObject.Null;
      if (!isNull && !ctx.options.doNotLogTiming)
        ctx.parent.events.log.next(LogEntry.info(`Created ${update.obj.label} in ${formatTimespan(time)}.`));
    } else if (update.action === 'updated') {
      isNull = update.obj === StateObject.Null;
      if (!isNull && !ctx.options.doNotLogTiming)
        ctx.parent.events.log.next(LogEntry.info(`Updated ${update.obj.label} in ${formatTimespan(time)}.`));
    } else if (update.action === 'replaced') {
      isNull = update.obj === StateObject.Null;
      if (!isNull && !ctx.options.doNotLogTiming)
        ctx.parent.events.log.next(LogEntry.info(`Updated ${update.obj.label} in ${formatTimespan(time)}.`));
    }
  } catch (e) {
    ctx.changed = true;
    if (!ctx.hadError) ctx.newCurrent = root;
    doError(ctx, root, e, false);
    // (kept: whoever asked for it says it)
    if (!Task.isAbort(e) && !ctx.options.keepErrors) console.error(e);
    return;
  }

  const children = ctx.tree.children.get(root).values();
  while (true) {
    const next = children.next();
    if (next.done) return;
    if (isNull) doNull(ctx, next.value);
    else await updateSubtree(ctx, next.value);
  }
}

function resolveParams(ctx: UpdateContext, transform: StateTransform, src: StateObject, cell: StateObjectCell) {
  const prms = transform.transformer.definition.params;
  const definition = prms ? prms(src, ctx.parent.globalContext) : {};

  if (transform.version !== (transform as any)._normalized_param_version) {
    (transform.params as any) = ParamDefinition.normalizeParams(definition, transform.params, 'all');
    (transform as any)._normalized_param_version = transform.version;
  } else {
    const defaultValues = ParamDefinition.getDefaultValues(definition);
    (transform.params as any) = transform.params ? assignIfUndefined(transform.params, defaultValues) : defaultValues;
  }

  ParamDefinition.resolveRefs(definition, transform.params, (ref) => ctx.getCellData(ref, transform.ref));
  return { definition, values: transform.params };
}

async function updateNode(ctx: UpdateContext, currentRef: Ref): Promise<UpdateNodeResult> {
  const { oldTree, tree } = ctx;
  const current = ctx.cells.get(currentRef)!;
  const transform = current.transform;

  // Special case for Root
  if (current.transform.ref === StateTransform.RootRef) {
    return { action: 'none' };
  }

  const treeParent = ctx.cells.get(current.transform.parent);
  const isParentNull = treeParent?.obj === StateObject.Null;

  // Special case for when the immediate parent is null
  // This could happen then manually applying transforms to
  // already existing null nudes
  if (isParentNull) {
    current.sourceRef = treeParent.transform.ref;

    if (oldTree.transforms.has(currentRef) && current.params) {
      const oldParams = current.params.values;
      const oldCache = current.cache;
      dispose(transform, current.obj, oldParams, oldCache, ctx.parent.globalContext);

      current.params = undefined;
      current.obj = StateObject.Null;
      return { ref: currentRef, action: 'updated', obj: current.obj! };
    } else {
      current.params = undefined;
      return { ref: currentRef, action: 'created', obj: StateObject.Null };
    }
  }

  const parentCell =
    transform.transformer.definition.from.length === 0
      ? treeParent
      : StateSelection.findAncestorOfType(tree, ctx.cells, currentRef, transform.transformer.definition.from);
  if (!parentCell) {
    throw new Error(`No suitable parent found for '${currentRef}'`);
  }

  ctx.spine.current = current;

  const parent = parentCell.obj!;
  current.sourceRef = parentCell.transform.ref;

  const params = resolveParams(ctx, transform, parent, current);

  if (!oldTree.transforms.has(currentRef) || !current.params) {
    current.params = params;
    const obj = await createObject(ctx, current, transform.transformer, parent, params.values);
    updateTag(obj, transform);
    current.obj = obj;

    return { ref: currentRef, action: 'created', obj };
  } else {
    const oldParams = current.params.values;
    const oldCache = current.cache;
    const oldData = current.obj?.data;
    const newParams = params.values;
    current.params = params;

    const updateKind =
      !!current.obj && current.obj !== StateObject.Null
        ? await updateObject(ctx, current, transform.transformer, parent, current.obj!, oldParams, newParams)
        : StateTransformer.UpdateResult.Recreate;

    switch (updateKind) {
      case StateTransformer.UpdateResult.Recreate: {
        const oldObj = current.obj;
        dispose(transform, oldObj, oldParams, oldCache, ctx.parent.globalContext);

        const newObj = await createObject(ctx, current, transform.transformer, parent, newParams);

        updateTag(newObj, transform);
        current.obj = newObj;
        return { ref: currentRef, action: 'replaced', oldObj, obj: newObj };
      }
      case StateTransformer.UpdateResult.Updated:
        updateTag(current.obj, transform);
        return { ref: currentRef, action: 'updated', oldData, obj: current.obj! };
      case StateTransformer.UpdateResult.Null: {
        dispose(transform, current.obj, oldParams, oldCache, ctx.parent.globalContext);

        current.obj = StateObject.Null;
        return { ref: currentRef, action: 'updated', obj: current.obj! };
      }
      default:
        // (its dependents find it by its tags)
        updateTag(current.obj, transform);
        return { action: 'none' };
    }
  }
}

function dispose(transform: StateTransform, b: StateObject | undefined, params: any, cache: any, globalContext: any) {
  transform.transformer.definition.dispose?.(
    {
      b: b !== StateObject.Null ? b : void 0,
      params,
      cache,
    },
    globalContext,
  );
}

function updateTag(obj: StateObject | undefined, transform: StateTransform) {
  if (!obj || obj === StateObject.Null) return;
  (obj.tags as string[] | undefined) = transform.tags;
}

function runTask<T>(t: T | Task<T>, ctx: RuntimeContext) {
  if (typeof (t as any).runInContext === 'function') return (t as Task<T>).runInContext(ctx);
  return t as T;
}

/** The object of a node's last decorator that has one (one that failed has none), with the node's tags. */
function resolveDecorated(ctx: UpdateContext, ref: Ref): StateObject {
  const own = ctx.cells.get(ref)?.obj;
  if (!own) throw new Error('Unresolved dependency.');
  let obj = own;
  if (own !== StateObject.Null) for (const r of withDecorators(ctx.tree, ref)) obj = ctx.cells.get(r)?.obj ?? obj;
  if (obj === own || obj === StateObject.Null) return obj;
  // (a copy: an object's tags are its cell's)
  return Object.assign(Object.create(Object.getPrototypeOf(obj)), obj, { tags: ctx.tree.transforms.get(ref).tags });
}

function resolveDependencies(ctx: UpdateContext, cell: StateObjectCell) {
  const { dependsOn } = cell.dependencies;
  // a dependency with no cell is not linked (`DependencyWaiters`)
  const waited = ctx.dependencyWaiters.of(cell);
  if (dependsOn.length === 0 && waited.length === 0) return void 0;

  const { transform } = cell;
  const follows = !!transform.transformer.definition.followsDecorators;
  // One in a param's value may be missing: the value says so when it is read (`getValue`), and what reads it decides
  let given: (Ref | undefined)[] | undefined;
  const isGiven = (ref: Ref) =>
    (given ??= StateTransform.getGivenDependsOn(transform).map((r) => ctx.findRef(r) ?? r)).includes(ref);
  if (waited.some(isGiven)) throw new Error('Unresolved dependency.');

  const deps = Object.create(null);
  if (!follows) {
    for (const { transform, obj } of dependsOn) {
      if (obj) deps[transform.ref] = obj;
      else if (isGiven(transform.ref)) throw new Error('Unresolved dependency.');
    }
    if (!ctx.dependencyWaiters.byName.has(transform.ref)) return deps;
  }
  for (const name of StateTransform.getEffectiveDependsOn(transform)) {
    // (by the name it asked for)
    const ref = ctx.findRef(name) ?? name;
    if (!follows) {
      if (deps[ref]) deps[name] = deps[ref];
    } else if (ctx.cells.get(ref)?.obj || isGiven(ref)) deps[name] = resolveDecorated(ctx, ref);
  }
  return deps;
}

function createObject(
  ctx: UpdateContext,
  cell: StateObjectCell,
  transformer: StateTransformer,
  a: StateObject,
  params: any,
) {
  if (!cell.cache) cell.cache = Object.create(null);
  return runTask(
    transformer.definition.apply(
      { a, params, cache: cell.cache, spine: ctx.spine, dependencies: resolveDependencies(ctx, cell) },
      ctx.parent.globalContext,
    ),
    ctx.taskCtx,
  );
}

async function updateObject(
  ctx: UpdateContext,
  cell: StateObjectCell,
  transformer: StateTransformer,
  a: StateObject,
  b: StateObject,
  oldParams: any,
  newParams: any,
) {
  if (!transformer.definition.update) {
    return StateTransformer.UpdateResult.Recreate;
  }
  if (!cell.cache) cell.cache = Object.create(null);
  return runTask(
    transformer.definition.update(
      { a, oldParams, b, newParams, cache: cell.cache, spine: ctx.spine, dependencies: resolveDependencies(ctx, cell) },
      ctx.parent.globalContext,
    ),
    ctx.taskCtx,
  );
}
