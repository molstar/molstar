/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `state-tree` feature (plugin › Tools › State tree): the raw state tree for experts: its read-only model
// (`plugin.models.stateTree`), node selectors, and the commands that read and write it by node (`state.*`). A node is
// addressed by its ref or by a selector that matches exactly one; an operation on many nodes (`state.set-visibility`)
// takes a selector and is one step; a one-node operation whose selector matches several fails as ambiguous listing
// them. A failed cell is retried by `state.update { force: true }`, which is no step, and is never updated otherwise.
// What the page needs besides: what can be put under a node (`state.applicable`), a form's definition and values
// (`state.read-params`), a node's fold (`state.set-collapsed`, the cell's `cell:collapsed`, no step).

import { StateObject, StateTransform, StateTransformer } from '@molstar/core/state';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand, StructRunOptions } from '../../commands/types.js';
import { checkArgs } from '@molstar/ui/commands/validate';
import {
  Changed,
  cellOf,
  optional,
  removeCell,
  sameValue,
  setCellVisible,
  Unchanged,
} from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';
import { codeMessage } from '../../reporting/codes.js';
import { codedError } from '../../reporting/errors.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import { StateTreeModel, type StateNode } from './model.js';
import type { StateParts } from './parts.js';

export { StateTreeModel, type StateNode } from './model.js';
export { parseSelector, selectNodes } from './selector.js';

/** What can be put under a node: a transformer (`state.apply`) or an action (`state.run-action`), by id. */
export interface StateApplicable {
  readonly id: string;
  readonly name: string;
  readonly description?: string;
}

/** A form of the state tree: a cell's own params, or those of what is applied or run under a node. */
export interface StateParams {
  readonly definition: PD.Params;
  readonly values: Record<string, unknown>;
}

/** What `state.get` gives for one node. */
export interface StateNodeInfo extends Omit<StateNode, 'depth'> {
  readonly params: unknown;
  /** The actions that apply to it (`state.run-action`), by name. */
  readonly actions: readonly string[];
}

declare module '../../commands/types.js' {
  interface StructModels {
    /** The engine's whole node tree, read only (plugin › Tools › State tree). */
    readonly stateTree: StateTreeModel;
  }
}

declare module '../../commands/table.js' {
  interface StructCommandTable {
    /** A node (by ref or selector) with its params, or without `ref` every node. */
    'state.get': Cmd<{ ref?: string }, StateNodeInfo | { nodes: readonly StateNode[]; failed: number }>;
    /** `path`: where in the params `params` goes (dotted; whole there); none: merged into the params. `force`: retry a failed cell. */
    'state.update': Cmd<{ ref: string; path?: string; params: object; force?: boolean }>;
    'state.apply': Cmd<{ parent: string; transformer: string; params?: object }, { ref: Ref }>;
    'state.run-action': Cmd<{ ref: string; action: string; params?: object }>;
    'state.remove': Cmd<{ ref: string }>;
    'state.set-visibility': Cmd<{ selector: string; visible: boolean }>;
    /** A node's fold (its `cell:collapsed`, saved with the session): a view change, no step. */
    'state.set-collapsed': Cmd<{ ref: string; collapsed: boolean }>;
    /** What can be put under a node (`root`: the tree's root): the actions (v5's) and the transformers that apply. */
    'state.applicable': Cmd<
      { parent: string },
      { actions: readonly StateApplicable[]; transformers: readonly StateApplicable[] }
    >;
    /** A form's definition and values: the node's own params, or with `transformer` or `action` those it would take. */
    'state.read-params': Cmd<{ ref: string; transformer?: string; action?: string }, StateParams>;
  }
}

/** `value` set at the dotted `path` of a copy of `params`; undefined when the path leads through something that is no object. */
function withPath(params: unknown, path: string[], value: unknown): unknown {
  if (!path.length) return value;
  if (typeof params !== 'object' || params === null) return undefined;
  const [head, ...rest] = path;
  if (!(head in params)) return undefined;
  const inner = withPath((params as Record<string, unknown>)[head], rest, value);
  if (inner === undefined && rest.length) return undefined;
  const out = Array.isArray(params) ? [...params] : { ...params };
  (out as Record<string, unknown>)[head] = inner;
  return out;
}

/**
 * The command fields that name nodes (F-TREE-2): one node by a ref or a selector that matches it alone, many by a
 * selector, a parent by those or `root`. Their descriptions say so where a form or the command menu shows them.
 */
const NodeField = {
  one: () =>
    PD.Text('', {
      label: 'Node',
      description: 'A ref, or a selector that matches one node (`structure > representation[label*=cartoon]`)',
    }),
  many: () =>
    PD.Text('', {
      label: 'Nodes',
      description: 'A selector: every node it matches (`representation:hidden`, `#ref`, a list by `,`)',
    }),
  parent: (value = '') =>
    PD.Text(value, { label: 'Parent', description: '`root`, a ref, or a selector that matches one node' }),
};

/** `load`: the lazy part's import (a test's may fail). */
export function stateCommands(
  ctx: StructFeatureContext,
  load: () => Promise<typeof import('./parts.js')> = () => import('./parts.js'),
): StructCommand[] {
  const { engine } = ctx;
  const model = () => ctx.models.stateTree;
  const state = () => engine.state.data;

  /** The tree's root, as its ref or `root`: what a node can be applied to, never what is read or removed. */
  const isRoot = (what: string) => what === 'root' || what === StateTransform.RootRef;

  /** The one node a ref or a selector names. */
  const one = (what: string): string => {
    if (!isRoot(what) && state().cells.has(what)) return what;
    const found = model().select(what);
    if (found.length === 1) return found[0].ref;
    if (!found.length) throw codedError('struct.state.not-found', `No node '${what}'`);
    throw codedError(
      'struct.state.ambiguous',
      `'${what}' matches ${found.length} nodes: ${found
        .slice(0, 5)
        .map((n) => `${n.label} (${n.ref})`)
        .join(', ')}${found.length > 5 ? ', …' : ''}`,
      undefined,
      undefined,
      { matches: found.map((n) => n.ref) },
    );
  };

  /** The parent's ref, `root` allowed. */
  const parentOf = (what: string) => (isRoot(what) ? StateTransform.RootRef : one(what));

  /**
   * The lazy part (`parts.ts`, v5's actions registered with it), loaded at the first run that needs it; a failed load
   * is not kept, so the next run tries again.
   */
  let loading: Promise<StateParts> | undefined;
  const parts = () =>
    (loading ??= load().then(
      (m) => {
        m.addV5Actions(engine);
        return m.stateParts({ engine, model, parentOf });
      },
      (e) => {
        loading = undefined;
        throw e;
      },
    ));

  /**
   * v5's actions read around the read policy and `config.data` (a download, a file): only the person, the host and a
   * script run them, as `data.run-action` (plugin › Security › Origins); a file's, a link's or a URL's never.
   */
  const mayRunActions = (options: StructRunOptions | undefined) => {
    const origin = options?.scope?.origin ?? options?.origin ?? 'person';
    return origin === 'person' || origin === 'host' || origin === 'script';
  };
  const refuseActions = (options: StructRunOptions | undefined) => {
    if (mayRunActions(options)) return;
    const origin = options?.scope?.origin ?? options?.origin;
    const code = 'struct.data.origin-refused';
    throw codedError(code, codeMessage(code, { origin }), undefined, undefined, { origin });
  };

  /** Params checked against a definition the run would use (EC-246): `invalid` before anything runs, when it is known. */
  const paramsProblem = (params: object | undefined, definition: () => PD.Params | undefined) => {
    if (!params) return undefined;
    let def: PD.Params | undefined;
    try {
      def = definition();
    } catch {
      return undefined; // the run says what is wrong (no such node, transformer or action)
    }
    const problem = def ? checkArgs(def, params, 'params.') : undefined;
    return problem ? { message: problem.message, field: problem.field, code: 'struct.state.bad-params' } : undefined;
  };

  const get: StructCommand<{ ref?: string }, StateNodeInfo | { nodes: readonly StateNode[]; failed: number }> = {
    id: 'state.get',
    title: 'Read the state tree',
    category: 'State',
    effect: 'read',
    safe: true,
    params: () => ({ ref: optional(NodeField.one()) }),
    async run(args) {
      if (args.ref === undefined) {
        const nodes = model().nodes;
        return { data: { nodes, failed: model().failed }, message: `${nodes.length} nodes` };
      }
      const ref = one(args.ref);
      const p = await parts();
      const { depth: _, ...node } = model().get(ref)!;
      return { data: { ...node, params: cellOf(engine, ref).transform.params, actions: p.actionsOf(ref) } };
    },
  };

  /**
   * Runs a failed cell again: it and what hung from it removed and added back in one commit, the cell with a new
   * version (refs, tags and params kept). A commit that throws puts the tree back as it was.
   */
  const retry = async (ref: Ref) => {
    const before = state().tree;
    const b = engine.build();
    const removed = b.currentTree.remove(ref);
    // parents before children, whatever order the removal listed them in
    const pending = removed.map((t) => (t.ref === ref ? StateTransform.withParams(t, t.params) : t));
    const added = new Set<string>();
    while (pending.length) {
      const at = pending.findIndex((t) => t.ref === ref || added.has(t.parent));
      b.currentTree.add(pending[at]);
      added.add(pending[at].ref);
      pending.splice(at, 1);
    }
    try {
      await b.commit();
    } catch (e) {
      await engine.runTask(state().updateTree(before, { canUndo: false }));
      throw e;
    }
  };

  const update: StructCommand<{ ref: string; path?: string; params: object; force?: boolean }> = {
    id: 'state.update',
    title: 'Update a node',
    category: 'State',
    effect: 'commit',
    coalesce: 'state.update',
    params: () => ({
      ref: NodeField.one(),
      path: optional(PD.Text('')),
      params: PD.Value<object>({}),
      force: optional(PD.Boolean(false)),
    }),
    async run(args) {
      const ref = one(args.ref);
      const cell = cellOf(engine, ref);
      const label = model().get(ref)?.label ?? ref;
      if (args.force) {
        // a retry is no step: nothing the person edited
        if (cell.status !== 'error') return Unchanged(`'${label}' did not fail`);
        await retry(ref);
        const again = cellOf(engine, ref);
        return Unchanged(
          again.status === 'error' ? `'${label}' failed again: ${again.errorText ?? ''}` : `Ran '${label}' again`,
        );
      }
      if (cell.status === 'error') {
        throw codedError(
          'struct.state.failed-cell',
          `'${label}' failed (${cell.errorText ?? 'no reason'}): retry it with force, or remove it`,
          undefined,
          undefined,
          { ref },
        );
      }
      const old = (cell.transform.params ?? {}) as Record<string, unknown>;
      const path = args.path ? args.path.split('.') : [];
      const next = path.length ? withPath(old, path, args.params) : { ...old, ...args.params };
      if (next === undefined) throw codedError('struct.state.no-path', `'${label}' has no param '${args.path}'`);
      if (sameValue(old, next)) return Unchanged(`'${label}' already has these params`);
      await engine
        .build()
        .to(ref)
        .update(next as never)
        .commit();
      const after = cellOf(engine, ref);
      if (after.status === 'error') {
        // the cell keeps the values it had: an update that fails is put back (the person's edit is kept in the form)
        await engine.build().to(ref).update(old).commit();
        throw codedError(
          'struct.state.failed-cell',
          `'${label}' failed with those values: ${after.errorText ?? 'no reason'}`,
          undefined,
          undefined,
          { ref },
        );
      }
      return Changed(`Updated '${label}'`);
    },
  };

  const apply: StructCommand<{ parent: string; transformer: string; params?: object }, { ref: Ref }> = {
    id: 'state.apply',
    title: 'Add a node',
    category: 'State',
    effect: 'commit',
    reshapesScene: true,
    params: () => ({ parent: NodeField.parent(), transformer: PD.Text(''), params: optional(PD.Value<object>({})) }),
    check(input) {
      const args = input as { parent: string; transformer: string; params?: object };
      return paramsProblem(args.params, () => {
        const t = StateTransformer.getAll().find((x) => x.id === args.transformer);
        const obj = state().cells.get(parentOf(args.parent))?.obj;
        return t?.definition.params?.(obj as StateObject, engine) as PD.Params | undefined;
      });
    },
    async run(args) {
      const parent = parentOf(args.parent);
      const { transformer, params } = (await parts()).applyPlan(parent, args.transformer, args.params);
      const made = engine
        .build()
        .to(parent)
        .apply(transformer, params as never);
      await made.commit();
      const cell = cellOf(engine, made.ref);
      if (cell.status === 'error') {
        throw codedError(
          'struct.state.failed-cell',
          `'${args.transformer}' failed: ${cell.errorText ?? 'no reason'}`,
          undefined,
          undefined,
          { ref: made.ref },
        );
      }
      return { ...Changed(`Added '${model().get(made.ref)?.label ?? args.transformer}'`), data: { ref: made.ref } };
    },
  };

  const runAction: StructCommand<{ ref: string; action: string; params?: object }> = {
    id: 'state.run-action',
    title: 'Run an action',
    category: 'State',
    effect: 'commit',
    reshapesScene: true,
    params: () => ({ ref: NodeField.parent(), action: PD.Text(''), params: optional(PD.Value<object>({})) }),
    check(input) {
      const args = input as { ref: string; action: string; params?: object };
      return paramsProblem(args.params, () => {
        const cell = state().cells.get(parentOf(args.ref));
        const action = cell?.obj
          ? state()
              .actions.fromCell(cell, engine)
              .find((a) => a.definition.display.name === args.action || a.id === args.action)
          : undefined;
        return action?.definition.params?.(cell!.obj!, engine) as PD.Params | undefined;
      });
    },
    async run(args, _ctx, _signal, options) {
      refuseActions(options);
      const ref = parentOf(args.ref);
      const { action: found, params } = (await parts()).actionPlan(ref, args.action, args.params);
      await engine.runTask(state().applyAction(found, params as never, ref));
      return Changed(`Ran '${found.definition.display.name}'`);
    },
  };

  const remove: StructCommand<{ ref: string }> = {
    id: 'state.remove',
    title: 'Remove a node',
    category: 'State',
    effect: 'commit',
    reshapesScene: true,
    params: () => ({ ref: NodeField.one() }),
    async run(args) {
      const ref = one(args.ref);
      const label = model().get(ref)?.label ?? ref;
      await removeCell(engine, ref);
      return Changed(`Removed '${label}'`);
    },
  };

  const setVisibility: StructCommand<{ selector: string; visible: boolean }> = {
    id: 'state.set-visibility',
    title: 'Show or hide nodes',
    category: 'State',
    effect: ctx.config.scene.visibilityUndoable ? 'commit' : 'view',
    coalesce: 'scene.set-visibility',
    params: () => ({ selector: NodeField.many(), visible: PD.Boolean(true) }),
    async run(args) {
      const direct = state().cells.has(args.selector) && args.selector !== StateTransform.RootRef;
      const refs = direct
        ? [args.selector]
        : model()
            .select(args.selector)
            .map((n) => n.ref);
      if (!refs.length) throw codedError('struct.state.not-found', `No node '${args.selector}'`);
      let n = 0;
      for (const ref of refs) if (setCellVisible(engine, ref, args.visible)) n++;
      if (!n)
        return Unchanged(
          `${refs.length === 1 ? 'The node is' : `The ${refs.length} nodes are`} already ${args.visible ? 'shown' : 'hidden'}`,
        );
      return Changed(`${args.visible ? 'Shown' : 'Hidden'} ${n} node${n === 1 ? '' : 's'}`);
    },
  };

  const setCollapsed: StructCommand<{ ref: string; collapsed: boolean }> = {
    id: 'state.set-collapsed',
    title: 'Fold or unfold a node',
    category: 'State',
    effect: 'view',
    safe: true,
    params: () => ({ ref: NodeField.one(), collapsed: PD.Boolean(true) }),
    async run(args) {
      const ref = one(args.ref);
      const label = model().get(ref)?.label ?? ref;
      if (!!cellOf(engine, ref).state.isCollapsed === args.collapsed)
        return Unchanged(`'${label}' is already ${args.collapsed ? 'folded' : 'open'}`);
      state().updateCellState(ref, { isCollapsed: args.collapsed });
      return Changed(`${args.collapsed ? 'Folded' : 'Opened'} '${label}'`);
    },
  };

  const applicable: StructCommand<
    { parent: string },
    { actions: readonly StateApplicable[]; transformers: readonly StateApplicable[] }
  > = {
    id: 'state.applicable',
    title: 'What can be added under a node',
    category: 'State',
    effect: 'read',
    safe: true,
    params: () => ({ parent: NodeField.parent('root') }),
    async run(args, _ctx, _signal, options) {
      const parent = parentOf(args.parent);
      const { actions, transformers } = (await parts()).applicable(parent, mayRunActions(options));
      return {
        data: { actions, transformers },
        message: `${actions.length} actions, ${transformers.length} transformers`,
      };
    },
  };

  const readParams: StructCommand<{ ref: string; transformer?: string; action?: string }, StateParams> = {
    id: 'state.read-params',
    title: 'Read a node’s form',
    category: 'State',
    effect: 'read',
    safe: true,
    params: () => ({ ref: NodeField.parent(), transformer: optional(PD.Text('')), action: optional(PD.Text('')) }),
    async run(args, _ctx, _signal, options) {
      if (args.action !== undefined) refuseActions(options);
      return { data: (await parts()).readParams(args, one) };
    },
  };

  return [get, update, apply, runAction, remove, setVisibility, setCollapsed, applicable, readParams];
}

export const StateTree: StructFeature = {
  id: 'state-tree',
  title: 'State tree',
  depends: ['scene'],
  models: (ctx) => ({
    stateTree: new StateTreeModel(
      () => ctx.engine,
      ctx.engineData,
      (ref) => ctx.models.scene?.get(ref)?.kind,
      (ref) => ctx.models.scene?.get(ref)?.label,
    ),
  }),
  commands: (ctx) => stateCommands(ctx),
};
