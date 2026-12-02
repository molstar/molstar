/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `scene.read-node` (plugin › Scene › Read a node): a scene node's own params and their definition, what a view's form
// edits (an inspector) without reaching the engine. A read: no step, not recorded; what is picked is the view's.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import type { PluginContext } from '@molstar/plugin/context';
import type { StructCommand } from '../../commands/types.js';
import type { Transactions } from '@molstar/ui/commands/transactions';
import { StructureRepresentation3D } from '@molstar/plugin/state/transforms/structure/representation';
import { composeCell, type StructSceneModel } from '../../models/scene.js';
import { lookCatalogDefinition } from '../look/index.js';
import { currentDefinition, notFound, optional } from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';

/** A node's params as they are now and their definition, on the cell's data. */
export interface SceneNodeParams {
  readonly params: object;
  readonly definition: PD.Params;
  /**
   * A structure representation's choices listed but not loaded, by param (`type`, `colorTheme`, `sizeTheme`): the
   * look's catalog (plugin › Themes › Catalog); a pick of one loads it before the update.
   */
  readonly pending?: Readonly<Record<string, readonly string[]>>;
}

/**
 * `scene.read-node { node, committed? }`: a node's params and definition, committed ⊕ pending (an open transaction's
 * value at its path laid over, plugin › Models › Overlay), the engine's alone with `committed`; `null` for a node
 * without params.
 */
export function readNodeCommand(
  engine: PluginContext,
  scene: () => StructSceneModel,
  transactions?: Transactions,
  config: object = {},
) {
  const command: StructCommand<{ node: Ref; committed?: boolean }, SceneNodeParams | null> = {
    id: 'scene.read-node',
    title: 'Read a scene node',
    category: 'Scene',
    effect: 'read',
    safe: true,
    record: false,
    params: () => ({ node: PD.Text(''), committed: optional(PD.Boolean(false)) }),
    async run(args) {
      if (!scene().get(args.node)) throw notFound('scene node', args.node);
      const cell = engine.state.data.cells.get(args.node);
      const own = cell?.transform.params as object | undefined;
      const params = own && !args.committed ? composeCell(transactions, args.node, own) : own;
      // the definition now, not the one dated from the cell's last update (a type or theme registered since: plugin ›
      // Scene › Commands, `currentDefinition`)
      const definition = cell?.params?.definition ? currentDefinition(engine, args.node) : undefined;
      if (!definition || !params) return { changed: false, data: null };
      // a structure representation's form lists the catalog, never only what has loaded (plugin › Themes › Catalog)
      if (cell?.transform.transformer === StructureRepresentation3D) {
        const drawn = engine.state.data.cells.get(cell.transform.parent)?.obj?.data as Structure | undefined;
        const wide = await lookCatalogDefinition(config, engine, definition, params as Record<string, unknown>, drawn);
        return { changed: false, data: { params, definition: wide.definition, pending: wide.pending } };
      }
      return { changed: false, data: { params, definition } };
    },
  };
  return command;
}
