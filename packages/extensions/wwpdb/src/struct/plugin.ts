/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// wwPDB's Struct* plugin part, loaded (the package's `_spec`, Plugin part): the connections' commands, v5's
// `wwPDBStructConn` functions by a structure's ref (v5's by its entry id): the file's `struct_conn` listed (a read),
// a connection inspected (its residues and atoms as components, the camera on them, carbohydrate symbols hidden: one
// step) and the inspections cleared (one step). Imported only by the stub's `load`.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { codedError, type StructCommand, type StructExtension, type StructModels } from '@molstar/struct-plugin';
import type { StructEngineContext } from '@molstar/struct-plugin/extensions/types';
import { StructConnInspection, type StructConnStructureCell } from '../struct-conn/index.js';
import {
  type Connection,
  type ConnectionsArgs,
  type InspectConnectionArgs,
  WwpdbCommandIds as Ids,
  WwpdbId,
} from './types.js';

type Engine = StructEngineContext['engine'];
const Engines = new WeakMap<object, Engine>();

function commands(models: StructModels): StructCommand[] {
  const of = (ref: string) => {
    const engine = Engines.get(models);
    if (!engine) throw codedError('struct.extension.failed', 'The wwPDB part has no engine');
    const cell = engine.state.data.cells.get(ref) as StructConnStructureCell | undefined;
    const structure = cell?.obj?.data;
    if (!cell || !structure?.model)
      throw codedError('struct.scene.not-found', `No structure '${ref}'`, undefined, undefined, { ref });
    return { engine, cell, structure };
  };
  /** v5's records, read once a model (v5's `_staticPropertyData` key). */
  const recordsOf = (s: ReturnType<typeof of>['structure']): Record<string, Connection> =>
    (s.model._staticPropertyData['wwpdb-struct-conn-extension-data'] ??= StructConnInspection.extract(s.model));

  const list: StructCommand<ConnectionsArgs, readonly Connection[]> = {
    id: Ids.connections,
    title: 'List the connections (struct_conn)',
    category: 'Connections',
    effect: 'read',
    params: () => ({ structure: PD.Text('') }),
    async run(args) {
      const { structure } = of(args.structure);
      const data = Object.values(recordsOf(structure));
      return { data, changed: false, message: `${data.length} connection${data.length === 1 ? '' : 's'}` };
    },
  };

  const inspect: StructCommand<InspectConnectionArgs, number> = {
    id: Ids.inspectConnection,
    title: 'Inspect a connection',
    category: 'Connections',
    effect: 'commit',
    params: () => ({ structure: PD.Text(''), id: PD.Text(''), keepExisting: PD.Boolean(false) }),
    async run(args) {
      const { engine, cell, structure } = of(args.structure);
      const conn = recordsOf(structure)[args.id];
      if (!conn)
        throw codedError('struct.scene.not-found', `The structure has no connection "${args.id}" (struct_conn)`);
      if (!args.keepExisting) await StructConnInspection.removeAll(engine, cell);
      const atoms = await StructConnInspection.add(engine, cell, conn);
      StructConnInspection.hideSnfg(engine, cell);
      return { data: atoms, changed: true, message: `Inspected ${conn.id}: ${atoms} of its 2 atoms` };
    },
  };

  const clear: StructCommand<ConnectionsArgs> = {
    id: Ids.clearConnections,
    title: 'Clear the connection inspections',
    category: 'Connections',
    effect: 'commit',
    params: () => ({ structure: PD.Text('') }),
    async run(args) {
      const { engine, cell } = of(args.structure);
      await StructConnInspection.removeAll(engine, cell);
      StructConnInspection.unhideSnfg(engine, cell);
      return { changed: true, message: 'Cleared the connection inspections' };
    },
  };
  return [list, inspect, clear] as StructCommand[];
}

/** wwPDB, loaded: what the stub (`Wwpdb`) declares. */
export const WwpdbLoaded: StructExtension = {
  id: WwpdbId,
  title: 'wwPDB',
  engineHook({ engine, registrar, models }) {
    Engines.set(models, engine);
    registrar.add(() => void Engines.delete(models));
  },
  commands: (ctx) => commands(ctx.models),
};
