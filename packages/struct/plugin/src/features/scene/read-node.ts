/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `scene.read-node` (plugin › Scene › Read a node): a scene node's own params and their definition, what a view's form
// edits (an inspector) without reaching the engine. A read: no step, not recorded; what is picked is the view's.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { PluginContext } from '@molstar/plugin/context';
import type { StructCommand } from '../../commands/types.js';
import type { StructSceneModel } from '../../models/scene.js';
import { notFound } from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';

/** A node's params as they are now and their definition, on the cell's data. */
export interface SceneNodeParams {
  readonly params: object;
  readonly definition: PD.Params;
}

/** `scene.read-node { node }`: a node's params and definition; `null` for a node without params. */
export function readNodeCommand(engine: PluginContext, scene: () => StructSceneModel) {
  const command: StructCommand<{ node: Ref }, SceneNodeParams | null> = {
    id: 'scene.read-node',
    title: 'Read a scene node',
    category: 'Scene',
    effect: 'read',
    safe: true,
    record: false,
    params: () => ({ node: PD.Text('') }),
    async run(args) {
      if (!scene().get(args.node)) throw notFound('scene node', args.node);
      const cell = engine.state.data.cells.get(args.node);
      const data =
        cell?.params?.definition && cell.transform.params
          ? { params: cell.transform.params as object, definition: cell.params.definition }
          : null;
      return { changed: false, data };
    },
  };
  return command;
}
