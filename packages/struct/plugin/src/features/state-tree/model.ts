/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `plugin.models.stateTree` (plugin › Tools › State tree): the engine's whole node tree, read only, as rows in tree
// order with their depth: what the state tree page shows and what the node selectors select over. Read on demand and
// cached by the engine's write (`revision`): nothing is derived while nobody reads.

import { transientCells } from '../../engine/transient-cells.js';
import type { ReadonlyState } from '@molstar/core/reactive';
import type { PluginContext } from '@molstar/plugin/context';
import type { EngineDataChange } from '../../engine/bridge.js';
import type { Ref } from '../../models/scene-types.js';
import { type SelectableNode, selectNodes } from './selector.js';

export interface StateNode extends SelectableNode {
  readonly depth: number;
  readonly status: 'ok' | 'pending' | 'error';
  readonly error?: string;
  /** The cell's `cell:collapsed` (the page folds its children). */
  readonly collapsed: boolean;
  /** A step the tree hides (a parse). */
  readonly ghost: boolean;
  readonly children: readonly Ref[];
}

export class StateTreeModel {
  #cache: { revision: number; nodes: readonly StateNode[] } | undefined;

  constructor(
    private readonly engine: () => PluginContext,
    private readonly data: ReadonlyState<EngineDataChange>,
    private readonly sceneKind: (ref: Ref) => string | undefined,
    private readonly sceneLabel: (ref: Ref) => string | undefined,
  ) {}

  /** Moves with every write of the engine's data tree. */
  get revision(): ReadonlyState<EngineDataChange> {
    return this.data;
  }

  /** Every node but the root, in tree order. */
  get nodes(): readonly StateNode[] {
    const revision = this.data.value.revision;
    if (this.#cache?.revision === revision) return this.#cache.nodes;
    const state = this.engine().state.data;
    // a drawing is not the document: its cells hidden (plugin › Engine › Transient cells)
    const transient = transientCells(state);
    const kids = (ref: Ref) =>
      [...(state.tree.children.get(ref)?.values() ?? [])].filter(
        (c) => !transient?.isTransient(state.tree.transforms.get(c)),
      );
    const out: StateNode[] = [];
    const visit = (ref: Ref, depth: number) => {
      for (const child of kids(ref)) {
        const cell = state.cells.get(child);
        if (!cell) continue;
        const t = cell.transform;
        const status = cell.status === 'error' ? 'error' : cell.status === 'ok' ? 'ok' : 'pending';
        out.push({
          ref: child,
          parent: ref === state.tree.root.ref ? undefined : ref,
          kind: this.sceneKind(child) ?? 'cell',
          label: this.sceneLabel(child) ?? cell.obj?.label ?? t.transformer.id,
          transformer: t.transformer.id,
          tags: t.tags ?? [],
          hidden: !!cell.state.isHidden,
          failed: cell.status === 'error',
          decorator: !!t.transformer.definition.isDecorator,
          depth,
          status,
          ...(cell.status === 'error' && cell.errorText ? { error: cell.errorText } : {}),
          collapsed: !!cell.state.isCollapsed,
          ghost: !!cell.state.isGhost,
          children: kids(child),
        });
        visit(child, depth + 1);
      }
    };
    visit(state.tree.root.ref, 0);
    this.#cache = { revision, nodes: out };
    return out;
  }

  get(ref: Ref): StateNode | undefined {
    return this.nodes.find((n) => n.ref === ref);
  }

  /** The nodes a selector matches (plugin › Tools › State tree, Selectors). */
  select(selector: string): StateNode[] {
    return selectNodes(selector, this.nodes) as StateNode[];
  }

  /** How many cells failed: the page's toolbar count. */
  get failed(): number {
    return this.nodes.filter((n) => n.failed).length;
  }
}
