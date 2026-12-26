/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `structure` feature (plugin › Scene › Switches): an assembly, model or symmetry switch updates the structure
// cell's params in place, so its id stays and what hangs from it (components, representations, looks) is derived
// again by the engine; a transform, a removal, custom properties on demand.

import { SpacegroupCell } from '@molstar/core/math/geometry';
import { Mat4 } from '@molstar/core/math/linear-algebra';
import type { AssetManager } from '@molstar/core/util/assets';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ModelSymmetry } from '@molstar/model/formats/structure/property/symmetry';
import type { Model } from '@molstar/model/model/structure/model';
import type { Trajectory } from '@molstar/model/model/structure/trajectory';
import { structureNumbering } from '@molstar/engine/behavior/dynamic/custom-props/structure-info';
import type { PluginContext } from '@molstar/engine/context';
import {
  NoComputedBondsProvider,
  PerUnitBondProvider,
} from '@molstar/model/model/structure/structure/unit/bonds/providers';
import type { PluginRegistryEntry } from '@molstar/engine/spec';
import { ModelUnitcell3D } from '@molstar/engine/state/transforms/structure/unitcell';
import type { Cmd } from '../../commands/table.js';
import type { PreparedRun, StructCommand } from '../../commands/types.js';
import { setPlacement } from '../../engine/decorators.js';
import { EngineTransformers } from '../../models/scene-kinds.js';
import {
  Changed,
  cellOf,
  nodeOf,
  optional,
  removeCell,
  sameValue,
  setCellVisible,
  Unchanged,
  updateCellParams,
  currentDefinition,
  setParamPath,
} from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';
import { codedError } from '../../reporting/errors.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import { HierarchyPresetEntries } from './hierarchy-presets.js';

/** Properties made before the run had its turn, and how they were before that. */
class PreparedProperties implements PreparedRun {
  constructor(readonly were: readonly string[]) {}
  dispose() {}
}

declare module '../../commands/table.js' {
  interface StructCommandTable {
    /** `params`: the type's own beside the id (v5's whole `type`: dynamic bonds, merge by symmetry, bonds). */
    'structure.set-assembly': Cmd<{ structure: Ref; assembly: string; params?: object }>;
    'structure.set-model': Cmd<{ structure: Ref; model: number }>;
    'structure.set-symmetry': Cmd<{ structure: Ref; symmetry: string; params?: object }>;
    'structure.set-bonds': Cmd<{ structure: Ref; provider: string; params?: object }>;
    'structure.show-unit-cell': Cmd<{ structure: Ref; visible: boolean }>;
    /** The unit cell the eye made, removed (Scene's Extras › Unit cell › ⋯ › Remove); the eye makes it again. */
    'structure.remove-unit-cell': Cmd<{ structure: Ref }>;
    /**
     * One param of a unit cell (`ref`: its node, Scene's Extras › Unit cell) by its dotted path (v5's: opacity, quality,
     * ref, attachment, …): a node's update command, so a form edits it through `models.scene.editParam`.
     */
    'structure.update-unit-cell': Cmd<{ ref: Ref; path: string; value: unknown }>;
    'structure.transform': Cmd<{ structure: Ref; matrix: Mat4 }>;
    'structure.reset-transform': Cmd<{ structure: Ref }>;
    'structure.remove': Cmd<{ structure: Ref }>;
    /** `params`: a property's own by its id (v5's per-property params); given, it is computed again with them. */
    'structure.compute-properties': Cmd<{
      structure: Ref;
      properties: readonly string[];
      params?: Readonly<Record<string, object>>;
    }>;
    /**
     * v5's Source panel's hierarchy preset on a loaded structure: its trajectory's models and structures made again by
     * the preset (an id or alias of the engine's: default, all models, unit cell, supercell, crystal contacts, …).
     */
    'structure.apply-hierarchy': Cmd<
      { structure: Ref; preset: string; params?: object },
      { structures: readonly Ref[] }
    >;
    /** v5's custom properties of a structure (its Source panel's): those that apply, with where each is. */
    'structure.list-properties': Cmd<{ structure: Ref }, readonly StructurePropertyRow[]>;
  }
}

/** Where bonds come from besides the built-in computation: the format's only (`none`), per unit (F-STRUCT-3). */
export const StructureBonds: PluginRegistryEntry = {
  structure: { bondProviders: [NoComputedBondsProvider, PerUnitBondProvider] },
};

/** A custom property that applies to a structure, and its state there (`structure.list-properties`). */
export interface StructurePropertyRow {
  readonly id: string;
  readonly label: string;
  /** `ready` also when the engine's data has it (computed by a representation, a theme: not through the plugin). */
  readonly state: 'absent' | 'computing' | 'ready' | 'failed';
  /** A failure's issue, kept (its code and message). */
  readonly issue?: { readonly code: string; readonly message: string };
  /** The provider's own params, their defaults its values now (v5's per-property params). */
  readonly params: PD.Params;
}

type RootParams = { type: { name: string; params?: Record<string, unknown> } };

export function structureCommands(ctx: StructFeatureContext): StructCommand[] {
  const { engine } = ctx;
  const structure = (ref: Ref) => nodeOf(ctx.models.scene, ref, ['structure'], 'structure');

  /** The structure cell's root definition replaced by `type` (other params kept). */
  /**
   * The structure cell's definition set to `name` with `params` (plugin › Scene › Switches): another kind keeps only the
   * params every kind shares (the bonds), the same kind all of its own.
   */
  const setType = async (ref: Ref, name: string, params: Record<string, unknown>) => {
    const cell = cellOf(engine, ref);
    const current = cell.transform.params as RootParams;
    const kept = current.type.name === name ? { ...current.type.params } : sharedParams(current.type.params);
    const next: RootParams = { ...current, type: { name, params: { ...kept, ...params } } };
    return updateCellParams(engine, ref, next);
  };

  const setAssembly: StructCommand<{ structure: Ref; assembly: string; params?: object }> = {
    id: 'structure.set-assembly',
    needs: ['loaded-structure'],
    title: 'Set assembly',
    category: 'Structure',
    effect: 'commit',
    coalesce: 'structure.set-assembly',
    reshapesScene: true,
    params: () => ({ structure: PD.Text(''), assembly: PD.Text(''), params: optional(PD.Value<object>({})) }),
    async run(args) {
      const node = structure(args.structure);
      const model = modelOf(engine, args.structure);
      // the type's own params beside the id (v5's Source panel applies the whole `type`): changed ones apply on the same
      // type too, so only an equal type is unchanged
      const own = { ...(args.params as Record<string, unknown> | undefined) };
      if (args.assembly === 'model') {
        if (!(await setType(args.structure, 'model', own))) return Unchanged(`'${node.label}' already shows the model`);
        return Changed(`'${node.label}': the model`);
      }
      const assemblies = model ? (ModelSymmetry.Provider.get(model)?.assemblies ?? []) : [];
      if (!assemblies.some((a) => a.id === args.assembly)) {
        throw codedError(
          'struct.structure.no-assembly',
          `'${node.label}' has no assembly '${args.assembly}'`,
          undefined,
          undefined,
          { assemblies: assemblies.map((a) => a.id) },
        );
      }
      // an assembly without an id is the first one
      const current = (cellOf(engine, args.structure).transform.params as RootParams).type;
      const shown = current.name === 'assembly' ? (current.params?.id as string) || assemblies[0].id : undefined;
      const same = shown === args.assembly && !Object.keys(own).length;
      if (same || !(await setType(args.structure, 'assembly', { ...own, id: args.assembly }))) {
        return Unchanged(`'${node.label}' already shows assembly ${args.assembly}`);
      }
      return Changed(`'${node.label}': assembly ${args.assembly}`);
    },
  };

  const setModel: StructCommand<{ structure: Ref; model: number }> = {
    id: 'structure.set-model',
    needs: ['loaded-structure'],
    title: 'Set model',
    category: 'Structure',
    effect: 'commit',
    reshapesScene: true,
    // a slider's drag with a `gesture` is one step
    coalesce: 'structure.set-model',
    params: () => ({
      structure: PD.Text(''),
      model: PD.Numeric(0, { min: 0, step: 1 }, { description: 'Counted from 0: the first is 0' }),
    }),
    async run(args) {
      const node = structure(args.structure);
      const modelRef = ancestorBy(engine, args.structure, EngineTransformers.modelFromTrajectory);
      if (!modelRef) throw codedError('struct.structure.no-models', `'${node.label}' has one model`);
      const trajectory = cellOf(engine, cellOf(engine, modelRef).transform.parent).obj?.data as Trajectory | undefined;
      const count = trajectory?.frameCount ?? 1;
      if (!Number.isInteger(args.model) || args.model < 0 || args.model >= count) {
        throw codedError(
          'struct.structure.no-model',
          `'${node.label}' has no model ${args.model + 1}`,
          `It has ${count}, counted from 0: model: 0 to ${count - 1}`,
        );
      }
      const params = cellOf(engine, modelRef).transform.params as { modelIndex: number };
      if (!(await updateCellParams(engine, modelRef, { ...params, modelIndex: args.model }))) {
        return Unchanged(`'${node.label}' already shows model ${args.model}`);
      }
      return Changed(`'${node.label}': model ${args.model + 1} of ${count}`);
    },
  };

  const setSymmetry: StructCommand<{ structure: Ref; symmetry: string; params?: object }> = {
    id: 'structure.set-symmetry',
    needs: ['loaded-structure'],
    title: 'Set symmetry',
    category: 'Structure',
    effect: 'commit',
    coalesce: 'structure.set-symmetry',
    reshapesScene: true,
    params: () => ({
      structure: PD.Text(''),
      // the kinds its model offers (model, assembly, symmetry, symmetry mates, …), checked by the run
      symmetry: PD.Text('symmetry'),
      params: optional(PD.Value<object>({})),
    }),
    async run(args) {
      const node = structure(args.structure);
      const definition = cellOf(engine, args.structure).params?.definition.type as
        | PD.Mapped<PD.NamedParams>
        | undefined;
      if (definition && !definition.select.options.some(([name]) => name === args.symmetry)) {
        throw codedError('struct.structure.no-symmetry', `'${node.label}' has no '${args.symmetry}'`);
      }
      if (!(await setType(args.structure, args.symmetry, (args.params ?? {}) as Record<string, unknown>))) {
        return Unchanged(`'${node.label}' already shows '${args.symmetry}'`);
      }
      return Changed(`'${node.label}': ${args.symmetry}`);
    },
  };

  const transform: StructCommand<{ structure: Ref; matrix: Mat4 }> = {
    id: 'structure.transform',
    needs: ['loaded-structure'],
    title: 'Transform structure',
    category: 'Structure',
    effect: 'commit',
    // a drag with a `gesture` is one step (F-MOVE-1)
    coalesce: 'structure.transform',
    params: () => ({ structure: PD.Text(''), matrix: PD.Mat4(Mat4.identity()) }),
    async run(args) {
      const node = structure(args.structure);
      if (!(await setPlacement(engine, args.structure, args.matrix)))
        return Unchanged(`'${node.label}' is already there`);
      return Changed(`Moved '${node.label}'`);
    },
  };

  const resetTransform: StructCommand<{ structure: Ref }> = {
    id: 'structure.reset-transform',
    needs: ['loaded-structure'],
    title: 'Reset transform',
    category: 'Structure',
    effect: 'commit',
    params: () => ({ structure: PD.Text('') }),
    async run(args) {
      const node = structure(args.structure);
      if (!(await setPlacement(engine, args.structure, 'loaded'))) {
        return Unchanged(`'${node.label}' is not moved`);
      }
      return Changed(`Reset '${node.label}'`);
    },
  };

  const remove: StructCommand<{ structure: Ref }> = {
    id: 'structure.remove',
    needs: ['loaded-structure'],
    title: 'Remove structure',
    category: 'Structure',
    effect: 'commit',
    reshapesScene: true,
    params: () => ({ structure: PD.Text('') }),
    async run(args) {
      const node = structure(args.structure);
      await removeCell(engine, removalRoot(engine, args.structure));
      return Changed(`Removed '${node.label}'`);
    },
  };

  interface ComputeArgs {
    structure: Ref;
    properties: readonly string[];
    params?: Readonly<Record<string, object>>;
  }
  const ensureAll = (args: ComputeArgs, assets: AssetManager | undefined, signal: AbortSignal) =>
    Promise.all(
      args.properties.map((p) =>
        ctx.models.properties.ensure(args.structure, p, {
          signal,
          ...(assets ? { assets } : {}),
          ...(args.params?.[p] ? { props: args.params[p] } : {}),
        }),
      ),
    );

  const computeProperties: StructCommand<ComputeArgs> = {
    id: 'structure.compute-properties',
    needs: ['loaded-structure'],
    title: 'Compute properties',
    category: 'Structure',
    effect: 'commit',
    params: () => ({
      structure: PD.Text(''),
      properties: PD.Value<readonly string[]>([]),
      params: optional(PD.Value<Readonly<Record<string, object>>>({})),
    }),
    // one may be fetched: before the run waits for its turn (a property is in no document)
    async before(args, run, signal) {
      const node = ctx.models.scene.get(args.structure);
      if (node?.kind !== 'structure') return undefined;
      const { properties } = ctx.models;
      const were = args.properties.map((p) => properties.status(args.structure, p).value.state);
      const failed = (await ensureAll(args, run.assets, signal)).find((s) => s.state === 'failed');
      if (failed?.state === 'failed') throw codedError(failed.issue.code, failed.issue.message);
      return new PreparedProperties(were);
    },
    async run(args, run, signal, options) {
      const node = structure(args.structure);
      const properties = ctx.models.properties;
      const { prepared } = options ?? {};
      const before =
        prepared instanceof PreparedProperties
          ? prepared.were
          : args.properties.map((p) => properties.status(args.structure, p).value.state);
      const after = await ensureAll(args, run.assets, signal);
      const failed = after.find((s) => s.state === 'failed');
      if (failed?.state === 'failed') throw codedError(failed.issue.code, failed.issue.message);
      if (before.every((s) => s === 'ready') && !args.params) return Unchanged(`'${node.label}' has them already`);
      return Changed(`Computed ${args.properties.length} on '${node.label}'`);
    },
  };

  /** The trajectory a structure was built from (its nearest ancestor holding one). */
  const trajectoryOf = (ref: Ref): Ref | undefined => {
    const cells = engine.state.data.cells;
    let t = cells.get(ref)?.transform;
    while (t && t.parent !== t.ref) {
      const parent = cells.get(t.parent);
      if (parent?.obj?.type.name === 'Trajectory') return t.parent;
      t = parent?.transform;
    }
    return undefined;
  };

  const applyHierarchy: StructCommand<
    { structure: Ref; preset: string; params?: object },
    { structures: readonly Ref[] }
  > = {
    id: 'structure.apply-hierarchy',
    needs: ['loaded-structure'],
    title: 'Build a structure as',
    category: 'Structure',
    effect: 'commit',
    reshapesScene: true,
    params: (_c, v) => {
      const select = engine.builders.structure.hierarchy.getPresetSelect();
      const known = v.preset === undefined || select.options.some(([o]) => o === v.preset);
      // an alias (`default`, `all-models`) or an unknown id is the run's to resolve or refuse
      return {
        structure: PD.Text(''),
        preset: known ? { ...select, label: 'Build as' } : PD.Text(''),
        params: optional(PD.Value<object>({})),
      };
    },
    async run(args, _c, signal, options) {
      const node = structure(args.structure);
      const hierarchy = engine.builders.structure.hierarchy;
      if (!hierarchy.has(args.preset)) {
        const known = hierarchy.providers.map((p) => p.id);
        throw codedError(
          'struct.structure.no-hierarchy',
          `No hierarchy preset '${args.preset}'`,
          `Presets: ${known.join(', ')}`,
          undefined,
          { allowed: known },
        );
      }
      const trajectory = trajectoryOf(args.structure);
      if (!trajectory)
        throw codedError('struct.structure.no-hierarchy', `'${node.label}' has no trajectory to rebuild`);
      const state = engine.state.data;
      const label = `'${node.label}': ${args.preset}`;
      const made = ctx.models.scene.makeAgain(args.structure);
      // (and their colors: Themes › Several structures)
      const placed = structureNumbering(engine).makeAgain(
        [...state.cells.values()].flatMap(({ obj, transform: { ref } }) =>
          obj?.type.name === 'Structure' && trajectoryOf(ref) === trajectory ? [ref] : [],
        ),
      );
      // one step: the engine's preset (its models and structures, its own representations none), then the plugin's
      // representation preset over what it made, as a load's (plugin › Loading)
      const r = await ctx.commands
        .group(
          label,
          async (scope) => {
            // v5's `hierarchy.applyPreset`: the trajectory's models (and what hangs from them) removed, the preset applied
            const remove = engine.build();
            for (const child of state.tree.children.get(trajectory).toArray()) remove.delete(child);
            await remove.commit();
            const before = new Set(state.cells.keys());
            const own = { ...(args.params as Record<string, unknown> | undefined) };
            await hierarchy.applyPreset(trajectory, args.preset, {
              ...own,
              representationPreset: 'preset-structure-representation-empty',
            });
            // the root structures it made (a component's structure hangs from one)
            const isStructure = (ref: Ref | undefined) => !!ref && state.cells.get(ref)?.obj?.type.name === 'Structure';
            const structures = [...state.cells.keys()].filter(
              (ref) => !before.has(ref) && isStructure(ref) && !isStructure(state.cells.get(ref)?.transform.parent),
            );
            ctx.models.scene.deriveNow(structures);
            if (structures.length && ctx.commands.commands.value.some((c) => c.id === 'structure.apply-preset')) {
              const preset =
                (own.representationPreset as string | undefined) || ctx.config.presets.defaultRepresentation;
              const applied = await scope.run('structure.apply-preset', {
                target: { structures, select: { all: true } },
                preset,
                mode: 'replace',
              });
              if (!applied.ok)
                throw codedError(applied.detail?.code ?? 'struct.structure.no-hierarchy', applied.message);
            }
            return structures;
          },
          undefined,
          { signal: options?.signal ?? signal },
        )
        .finally(() => {
          made();
          placed();
        });
      if (!r.ok)
        throw codedError(
          (r as { detail?: { code?: string } }).detail?.code ?? 'struct.structure.no-hierarchy',
          r.message,
        );
      return { ...Changed(label), data: { structures: r.value! } };
    },
  };

  const listProperties: StructCommand<{ structure: Ref }, readonly StructurePropertyRow[]> = {
    id: 'structure.list-properties',
    needs: ['loaded-structure'],
    title: 'List custom properties',
    category: 'Structure',
    effect: 'read',
    params: () => ({ structure: PD.Text('') }),
    async run(args) {
      structure(args.structure);
      const data = cellOf(engine, args.structure).obj?.data as Parameters<
        PluginContext['customStructureProperties']['getParams']
      >[0];
      // the engine's providers that apply and are not hidden: v5's Source panel's list (its auto-attach options)
      const params = engine.customStructureProperties.getParams(data);
      const options = (params.autoAttach as PD.MultiSelect<string> | undefined)?.options ?? [];
      const each = (params.properties as PD.Group<PD.Params> | undefined)?.params ?? {};
      const rows = options.map(([id, label]): StructurePropertyRow => {
        const status = ctx.models.properties.status(args.structure, id).value;
        // what the engine's data holds counts: a property a representation computed is computed
        const onData = !!data && engine.customStructureProperties.get(id)?.get(data).value !== undefined;
        const state = status.state === 'absent' && onData ? 'ready' : status.state;
        const own = each[id];
        return {
          id,
          label,
          state,
          ...(status.state === 'failed' ? { issue: { code: status.issue.code, message: status.issue.message } } : {}),
          params: own?.type === 'group' ? own.params : {},
        };
      });
      return { changed: false, data: rows };
    },
  };

  const setBonds: StructCommand<{ structure: Ref; provider: string; params?: object }> = {
    id: 'structure.set-bonds',
    needs: ['loaded-structure'],
    title: 'Set bonds',
    category: 'Structure',
    effect: 'commit',
    params: () => ({ structure: PD.Text(''), provider: PD.Text('default'), params: optional(PD.Value<object>({})) }),
    async run(args) {
      const node = structure(args.structure);
      const model = modelOf(engine, args.structure);
      const choice = engine.bondProviders.getParam(model) as PD.Mapped<PD.NamedParams>;
      const names = choice.select.options.map(([name]) => name as string);
      if (!names.includes(args.provider)) {
        throw codedError(
          'struct.structure.no-bonds',
          `No bonds '${args.provider}' for '${node.label}'`,
          undefined,
          undefined,
          { providers: names },
        );
      }
      const chosen = choice.map(args.provider);
      const defaults = chosen.type === 'group' ? PD.getDefaultValues((chosen as PD.Group<PD.Params>).params) : {};
      const bonds = { name: args.provider, params: { ...defaults, ...args.params } };
      const current = (cellOf(engine, args.structure).transform.params as RootParams).type;
      const now = (current.params?.bonds as { name: string; params?: object } | undefined) ?? { name: 'default' };
      // the same provider with the same params (stored, or its defaults when none are stored) changes nothing
      if (now.name === bonds.name && sameValue({ ...defaults, ...now.params }, bonds.params)) {
        return Unchanged(`'${node.label}' already has these bonds`);
      }
      if (!(await setType(args.structure, current.name, { bonds }))) {
        return Unchanged(`'${node.label}' already has these bonds`);
      }
      return Changed(`'${node.label}': bonds from '${args.provider}'`);
    },
  };

  /** The unit cell shown under a model (one a model, tagged or not), if any. */
  const unitCellOf = (modelRef: Ref): Ref | undefined => {
    const state = engine.state.data;
    let cell: Ref | undefined;
    for (const c of state.tree.children.get(modelRef)?.values() ?? []) {
      if (state.cells.get(c)?.transform.transformer === ModelUnitcell3D) cell = c;
    }
    return cell;
  };

  const showUnitCell: StructCommand<{ structure: Ref; visible: boolean }> = {
    id: 'structure.show-unit-cell',
    needs: ['loaded-structure'],
    title: 'Show unit cell',
    category: 'Structure',
    effect: 'commit',
    reshapesScene: true,
    params: () => ({ structure: PD.Text(''), visible: PD.Boolean(true) }),
    async run(args) {
      const node = structure(args.structure);
      const modelRef = cellOf(engine, args.structure).transform.parent;
      const model = modelOf(engine, args.structure);
      const symmetry = model && ModelSymmetry.Provider.get(model);
      if (!symmetry || SpacegroupCell.isZero(symmetry.spacegroup.cell)) {
        throw codedError('struct.structure.no-unit-cell', `'${node.label}' has no unit cell`);
      }
      const cell = unitCellOf(modelRef);
      if (cell) {
        if (!setCellVisible(engine, cell, args.visible)) {
          return Unchanged(`The unit cell is already ${args.visible ? 'shown' : 'hidden'}`);
        }
      } else {
        if (!args.visible) return Unchanged('The unit cell is already hidden');
        await engine.build().to(modelRef).apply(ModelUnitcell3D).commit();
      }
      return Changed(`${args.visible ? 'Shown' : 'Hidden'} the unit cell of '${node.label}'`);
    },
  };

  const removeUnitCell: StructCommand<{ structure: Ref }> = {
    id: 'structure.remove-unit-cell',
    needs: ['loaded-structure'],
    title: 'Remove unit cell',
    category: 'Structure',
    effect: 'commit',
    reshapesScene: true,
    params: () => ({ structure: PD.Text('') }),
    async run(args) {
      const node = structure(args.structure);
      const cell = unitCellOf(cellOf(engine, args.structure).transform.parent);
      if (!cell) return Unchanged(`'${node.label}' has no unit cell drawn`);
      await removeCell(engine, cell);
      return Changed(`Removed the unit cell of '${node.label}'`);
    },
  };

  const updateUnitCell: StructCommand<{ ref: Ref; path: string; value: unknown }> = {
    id: 'structure.update-unit-cell',
    needs: ['loaded-structure'],
    title: 'Update unit cell',
    category: 'Structure',
    effect: 'commit',
    coalesce: 'structure.update-unit-cell',
    params: () => ({ ref: PD.Text(''), path: PD.Text(''), value: PD.Value<unknown>(undefined) }),
    async run(args) {
      const cell = engine.state.data.cells.get(args.ref);
      if (cell?.transform.transformer !== ModelUnitcell3D) {
        throw codedError('struct.structure.no-unit-cell', `'${args.ref}' is no unit cell`);
      }
      const definition = currentDefinition(engine, args.ref);
      const next = setParamPath(cell.transform.params as object, definition, args.path, args.value, UnitCellPathCodes);
      const key = args.path.split('.')[0];
      const label = (definition?.[key] as PD.Any | undefined)?.label ?? key;
      if (!(await updateCellParams(engine, args.ref, next)))
        return Unchanged(`The unit cell's ${label} is already that`);
      return Changed(`The unit cell: ${label} changed`);
    },
  };

  return [
    setAssembly,
    setModel,
    setSymmetry,
    setBonds,
    showUnitCell,
    removeUnitCell,
    updateUnitCell,
    transform,
    resetTransform,
    remove,
    computeProperties,
    listProperties,
    applyHierarchy,
  ];
}

/** A unit cell's path edit refuses as a representation's does (plugin › Scene › Commands). */
const UnitCellPathCodes = {
  noPath: 'struct.representation.no-path',
  badValue: 'struct.representation.bad-value',
} as const;

/** The params every kind of root structure shares (`RootStructureDefinition`'s common params). */
const SharedParams = ['bonds', 'dynamicBonds'] as const;

function sharedParams(params: Record<string, unknown> | undefined): Record<string, unknown> {
  const out: Record<string, unknown> = {};
  for (const k of SharedParams) if (params && params[k] !== undefined) out[k] = params[k];
  return out;
}

/** The model a structure was built from. */
function modelOf(engine: PluginContext, structure: Ref): Model | undefined {
  const parent = cellOf(engine, structure).transform.parent;
  const obj = engine.state.data.cells.get(parent)?.obj;
  return obj?.type.name === 'Model' ? (obj.data as Model) : undefined;
}

function ancestorBy(engine: PluginContext, ref: Ref, transformer: string): Ref | undefined {
  const cells = engine.state.data.cells;
  let t = cells.get(ref)?.transform;
  while (t && t.parent !== t.ref) {
    t = cells.get(t.parent)?.transform;
    if (t?.transformer.id === transformer) return t.ref;
  }
  return undefined;
}

/** What removing a structure removes: its plumbing up to the first ancestor that holds anything else. */
function removalRoot(engine: PluginContext, structure: Ref): Ref {
  const state = engine.state.data;
  const root = state.tree.root.ref;
  let ref = structure;
  for (;;) {
    const parent = state.cells.get(ref)?.transform.parent;
    if (!parent || parent === root || parent === ref) return ref;
    if ((state.tree.children.get(parent)?.size ?? 0) > 1) return ref;
    ref = parent;
  }
}

export const Structure: StructFeature = {
  id: 'structure',
  title: 'Structures',
  depends: ['scene'],
  engine: { registry: [StructureBonds] },
  session: { transformers: [ModelUnitcell3D] },
  commands: structureCommands,
  init(ctx) {
    // the engine's hierarchy presets (`structure.apply-hierarchy`)
    const undo = HierarchyPresetEntries.map((entry) => ctx.engine.register(entry));
    return () => {
      for (const u of undo) u();
    };
  },
};
