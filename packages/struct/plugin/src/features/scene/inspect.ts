/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `scene.inspect` (plugin › Scene › Inspect): the node a scene view's inspector edits, the tree's picked row; and
// `plugin.models.inspected`, that node with its params and their definition, following it. View state: no step, never
// in a session; `scene.pick` stays the canvas's (what is under a point).

import { listen, type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { PluginContext } from '@molstar/plugin/context';
import type { StructCommand } from '../../commands/types.js';
import type { StructSceneModel } from '../../models/scene.js';
import { notFound } from '../../models/scene-edit.js';
import type { Ref, SceneNode } from '../../models/scene-types.js';

/** The inspected node: the node, its cell's params and their definition (none for a row that is no cell). */
export interface SceneInspection {
  readonly node: SceneNode;
  /** The cell's params as they are now (an Entities row has none). */
  readonly params?: object;
  /** Their definition, on the cell's data (a representation's types and themes as they apply to it). */
  readonly definition?: PD.Params;
}

/**
 * `plugin.models.inspected`: the inspected node, read again each time its version moves (an edit, an undo, a switch);
 * undefined when none is, or when the node goes (EC-37: its inspector closes).
 */
export class SceneInspectedModel {
  readonly #value = new State<SceneInspection | undefined>(undefined);
  readonly value: ReadonlyState<SceneInspection | undefined> = this.#value.asReadonly;
  #stop?: () => void;

  constructor(
    private readonly engine: PluginContext,
    private readonly scene: StructSceneModel,
  ) {}

  /** Inspects `ref` (`undefined`: nothing); false when it is inspected already. */
  set(ref: Ref | undefined): boolean {
    if (ref === this.#value.value?.node.id) return false;
    this.#stop?.();
    this.#stop = undefined;
    if (ref === undefined) {
      this.#value.set(undefined);
      return true;
    }
    const node = this.scene.node(ref);
    this.#read(node.value);
    this.#stop = listen(node, () => this.#read(node.value));
    return true;
  }

  #read(node: SceneNode | undefined) {
    if (!node) {
      this.#stop?.();
      this.#stop = undefined;
      this.#value.set(undefined);
      return;
    }
    const cell = this.engine.state.data.cells.get(node.id);
    this.#value.set({
      node,
      params: cell?.transform.params as object | undefined,
      definition: cell?.params?.definition,
    });
  }

  dispose() {
    this.#stop?.();
    this.#stop = undefined;
  }
}

/** `scene.inspect { node }`: a scene node by ref, or `null` for none; answers the inspection. */
export function inspectCommand(models: () => { scene: StructSceneModel; inspected: SceneInspectedModel }) {
  const command: StructCommand<{ node: Ref | null }, SceneInspection | null> = {
    id: 'scene.inspect',
    title: 'Inspect a scene node',
    category: 'Scene',
    effect: 'view',
    safe: true,
    record: false,
    params: () => ({ node: PD.Value<Ref | null>(null) }),
    async run(args) {
      const { scene, inspected } = models();
      if (args.node !== null && !scene.get(args.node)) throw notFound('scene node', args.node);
      const changed = inspected.set(args.node ?? undefined);
      return { changed, data: inspected.value.value ?? null };
    },
  };
  return command;
}
