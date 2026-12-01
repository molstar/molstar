/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// wwPDB's Struct* plugin part, loaded (the package's `_spec`, Plugin part): the connections' commands, v5's
// `wwPDBStructConn` functions by a structure's ref (v5's by its entry id): the file's `struct_conn` listed (a read),
// a connection inspected (its residues and atoms as components, the camera on them, carbohydrate symbols hidden: one
// step) and the inspections cleared (one step). Imported only by the stub's `load`.

import { MinimizeRmsd } from '@molstar/core/math/linear-algebra/3d/minimize-rmsd';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CCDFormat } from '@molstar/model/formats/structure/mmcif';
import type { Structure, Trajectory } from '@molstar/model/model/structure';
import {
  codedError,
  type StructCommand,
  type StructExtension,
  type StructExtensionContext,
  type StructModels,
} from '@molstar/struct-plugin';
import type { StructEngineContext } from '@molstar/struct-plugin/extensions/types';
import { ChemicalComponentSuperposition } from '../ccd/representation.js';
import { StructConnInspection, type StructConnStructureCell } from '../struct-conn/index.js';
import {
  type ChemicalComponentHierarchyValues,
  ChemicalComponentPreset,
  ChemicalComponentHierarchy,
} from '../struct-plugin.js';
import {
  type ChemicalComponentHierarchyArgs,
  type Connection,
  type ConnectionsArgs,
  type InspectConnectionArgs,
  WwpdbCommandIds as Ids,
  WwpdbId,
} from './types.js';

type Engine = StructEngineContext['engine'];
const Engines = new WeakMap<object, Engine>();

type Ctx = StructExtensionContext;

/**
 * v5's CCD hierarchy preset (`ChemicalCompontentTrajectoryHierarchyPreset`) as the load's hierarchy: the ideal
 * coordinates' structure (the trajectory's first model), the model coordinates' (its second), the second superposed on
 * the first unless the originals are kept, each with the Chemical Component preset of its coordinates, the one not
 * shown hidden. A trajectory of one model (a component without ideal or model coordinates): that one, by its type.
 */
function chemicalComponentHierarchy(ctx: Ctx): StructCommand<ChemicalComponentHierarchyArgs, { structures: string[] }> {
  return {
    id: Ids.chemicalComponentHierarchy,
    title: 'Build a chemical component’s ideal and model coordinates',
    category: 'Chemical components',
    effect: 'commit',
    params: () => ({
      trajectory: PD.Text(''),
      params: PD.Value<object | undefined>(undefined),
      visuals: PD.Boolean(true),
    }),
    async run(args, _run, signal, options) {
      const engine = Engines.get(ctx.models);
      if (!engine) throw codedError('struct.extension.failed', 'The wwPDB part has no engine');
      const cell = engine.state.data.cells.get(args.trajectory);
      const trajectory = cell?.obj?.data as Trajectory | undefined;
      if (!trajectory || !CCDFormat.is(trajectory.representative.sourceData))
        throw codedError(
          'struct.data.load-failed',
          'Not a chemical component (a CCD file): no Chemical Component hierarchy',
        );
      const defaults = PD.getDefaultValues(ChemicalComponentHierarchy.params({} as never));
      const v = { ...defaults, ...(args.params ?? {}) } as ChemicalComponentHierarchyValues;
      const builder = engine.builders.structure;
      // v5's properties nodes (its hierarchy's: each model's collapsed), as every load's (plugin › Loading › Hierarchy)
      const idealModel = await builder.createModel(args.trajectory, { modelIndex: 0 });
      await builder.insertModelProperties(idealModel, undefined, { isCollapsed: true });
      const ideal = await builder.createStructure(idealModel, { name: 'model', params: {} });
      await builder.insertStructureProperties(ideal);
      const sets: [string, CCDFormat.CoordinateType][] = [];
      if (trajectory.frameCount !== 2) {
        sets.push([ideal.ref, CCDFormat.CoordinateType.get(idealModel.obj!.data) ?? 'ideal']);
      } else {
        const modelModel = await builder.createModel(args.trajectory, { modelIndex: 1 });
        await builder.insertModelProperties(modelModel, undefined, { isCollapsed: true });
        const model = await builder.createStructure(modelModel, { name: 'model', params: {} });
        await builder.insertStructureProperties(model);
        if (!v.showOriginalCoordinates) {
          const [a, b] = ChemicalComponentSuperposition.positions(
            ideal.obj!.data as Structure,
            model.obj!.data as Structure,
          );
          if (!a)
            ctx.report({
              severity: 'warning',
              code: 'struct.data.load-failed',
              message: 'Cannot align chemical components whose atom sets are disjoint.',
            });
          else
            await ChemicalComponentSuperposition.transform(
              engine,
              model.cell!,
              MinimizeRmsd.compute({ a, b }).bTransform,
            );
        }
        sets.push([ideal.ref, 'ideal'], [model.ref, 'model']);
      }
      const structures = sets.map(([ref]) => ref);
      if (args.visuals !== false) {
        ctx.models.scene.deriveNow(structures);
        const hidden = (type: CCDFormat.CoordinateType) =>
          sets.length === 2 && v.shownCoordinateType !== 'both' && v.shownCoordinateType !== type;
        const r = await ctx.commands.group(
          'Chemical Component',
          async (group) => {
            for (const [ref, type] of sets) {
              const done = await group.run('structure.apply-preset', {
                target: { structures: [ref], select: { all: true } },
                preset: ChemicalComponentPreset.id,
                params: {
                  ...v.representationPresetParams,
                  aromaticBonds: v.aromaticBonds,
                  coordinateType: type,
                  isHidden: hidden(type),
                },
                mode: 'replace',
              });
              if (!done.ok) throw codedError('struct.data.load-failed', done.message);
            }
          },
          undefined,
          {
            signal: options?.signal ?? signal,
            ...(options?.origin ? { origin: options.origin } : {}),
            ...(options?.scope ? { scope: options.scope } : {}),
          },
        );
        if (!r.ok) throw codedError('struct.data.load-failed', r.message);
      }
      return {
        data: { structures },
        changed: true,
        message: sets.length === 2 ? 'The ideal and model coordinates' : `The ${sets[0][1]} coordinates`,
      };
    },
  };
}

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
  commands: (ctx) => [...commands(ctx.models), chemicalComponentHierarchy(ctx) as StructCommand],
};
