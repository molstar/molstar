/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// ANVIL's Struct* plugin part, loaded (the package's `_spec`, Plugin part): the engine hook registers the property and
// its query symbol and the membrane's representation (plugin › Extensions › Engine hook); the model is the row's
// state; the commands place, show, hide, remove, fit and style the membrane (each a step), compute and describe it (reads) and select the
// residues in it (v5's "Residues Embedded in Membrane"). Computed locally: nothing is fetched. Imported only by the
// stub's `load`.

import { Vec3 } from '@molstar/core/math/linear-algebra';
import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { Task } from '@molstar/core/task';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { StructureSelection } from '@molstar/model/model/structure';
import { DefaultQueryRuntimeTable } from '@molstar/model/script/runtime/query/compiler';
import {
  codedError,
  type Ref,
  type StructCommand,
  type StructExtension,
  type StructExtensionContext,
  type SceneKind,
} from '@molstar/struct-plugin';
import { currentDefinition, setCellVisible, setParamPath, updateCellParams } from '@molstar/struct-plugin/extension';
import { isTransmembrane, MembraneOrientation3D } from '../behavior.js';
// the settings from `prop.ts`, never `algorithm.ts` first: the two import each other, the property's first
import {
  MembraneOrientationParams as ANVILParams,
  type MembraneOrientationProps as ANVILProps,
  MembraneOrientationProvider,
} from '../prop.js';
import { MembraneOrientationRepresentationProvider, type MembraneOrientationProps } from '../representation.js';
import {
  appliesTo,
  bump,
  compute,
  type EnginePart,
  Engines,
  isShown,
  lookOf,
  membraneRef,
  PropName,
  place,
  readRow,
  removeMembrane,
  settingsOf,
  structureAt,
  thicknessOf,
} from './engine.js';
import { AnvilParams as Params } from './params.js';
import { MembraneTrack } from './track.js';
import {
  AnvilCommandIds as Ids,
  AnvilId,
  type FitArgs,
  type LookArgs,
  type MembraneInfo,
  MembraneKind,
  type MembraneModel,
  type MembraneRow,
  MinProteinLength,
  type SetArgs,
  type ShowArgs,
  type StructureArgs,
} from './types.js';

const category = 'Membrane';
const sameRow = (a: MembraneRow, b: MembraneRow) => JSON.stringify(a) === JSON.stringify(b);

/** The rows' model: each structure's row read from the engine, again at each engine update. */
class Model implements MembraneModel {
  readonly #rows = new Map<Ref, ReadonlyState<MembraneRow>>();
  readonly #applies = new Map<Ref, ReadonlyState<boolean>>();

  constructor(readonly part: EnginePart) {}

  applies(structure: Ref): ReadonlyState<boolean> {
    let s = this.#applies.get(structure);
    if (!s) {
      s = derive(this.part.revision, () => appliesTo(structureAt(this.part.engine, structure)));
      this.#applies.set(structure, s);
    }
    return s;
  }

  row(structure: Ref): ReadonlyState<MembraneRow> {
    let s = this.#rows.get(structure);
    if (!s) {
      s = derive(this.part.revision, () => readRow(this.part.engine, structure), sameRow);
      this.#rows.set(structure, s);
    }
    return s;
  }

  /** Forgets what is kept for structures gone (an engine update). */
  prune() {
    const cells = this.part.engine.state.data.cells;
    for (const map of [this.#rows, this.#applies] as Map<Ref, unknown>[])
      for (const ref of map.keys()) if (!cells.has(ref)) map.delete(ref);
  }
}

const Models = new WeakMap<object, Model>();

const round = (x: number, d = 1) => Math.round(x * 10 ** d) / 10 ** d;
const v3 = (v: Vec3, d: number) => [round(v[0], d), round(v[1], d), round(v[2], d)] as const;
const residues = (n: number) => `${n} residue${n === 1 ? '' : 's'}`;

function commands(ctx: StructExtensionContext): StructCommand[] {
  const { models } = ctx;
  const model = () => {
    const m = Models.get(models);
    if (!m) throw codedError('struct.extension.unknown', 'ANVIL is not loaded');
    return m;
  };

  /** The structure, applicable, with its label. */
  const structureOf = (ref: Ref) => {
    const m = model();
    const s = structureAt(m.part.engine, ref);
    if (!s) throw codedError('struct.scene.not-found', `No structure "${ref}"`, undefined, undefined, { ref });
    const name = models.scene.node(ref).value?.label ?? ref;
    if (!appliesTo(s)) {
      throw codedError(
        'struct.properties.not-applicable',
        `ANVIL places a membrane around atomic protein chains of ${MinProteinLength} residues or more; "${name}" has none`,
      );
    }
    return { m, s, name, engine: m.part.engine, part: m.part };
  };

  const cannotPlace = (name: string) =>
    codedError(
      'struct.properties.failed',
      `ANVIL could not place a membrane for "${name}": it needs protein chains with enough residues`,
    );

  /** Places and shows the membrane (with new settings when given): fails, changing nothing, when ANVIL cannot. */
  const placeAndShow = async (ref: Ref, settings: ANVILProps | undefined, signal: AbortSignal) => {
    const { s, name, engine, part } = structureOf(ref);
    try {
      await place(engine, ref, s, settings);
    } catch {
      throw cannotPlace(name);
    }
    const m = await compute(part, s, signal);
    if (!m) {
      await removeMembrane(engine, ref);
      throw cannotPlace(name);
    }
    return { name, thickness: round(thicknessOf(m)) };
  };

  const hide: StructCommand<StructureArgs> = {
    id: Ids.hide,
    title: 'Hide the membrane',
    category,
    effect: 'commit',
    params: Params.structure,
    async run(args) {
      const { name, engine } = structureOf(args.structure);
      const node = membraneRef(engine, args.structure);
      if (!node || !setCellVisible(engine, node, false))
        return { changed: false, message: `"${name}" shows no membrane` };
      return { changed: true, message: `Hid the membrane of "${name}"` };
    },
  };

  const remove: StructCommand<StructureArgs> = {
    id: Ids.remove,
    title: 'Remove the membrane',
    category,
    effect: 'commit',
    params: Params.structure,
    async run(args) {
      const { name, engine } = structureOf(args.structure);
      if (!(await removeMembrane(engine, args.structure)))
        return { changed: false, message: `"${name}" has no membrane drawn` };
      return { changed: true, message: `Removed the membrane of "${name}"` };
    },
  };

  // what takes long of a show, beside the lane: the show after it is a short edit (viewer › Scene › Other rows)
  const computed: StructCommand<StructureArgs> = {
    id: Ids.compute,
    title: 'Compute the membrane',
    category,
    effect: 'read',
    params: Params.structure,
    async run(args, _run, signal) {
      const { name, s, part } = structureOf(args.structure);
      const m = await compute(part, s, signal);
      if (!m) throw cannotPlace(name);
      return { changed: false, message: `The membrane of "${name}" is ${round(thicknessOf(m))} Å thick` };
    },
  };

  const show: StructCommand<ShowArgs> = {
    id: Ids.show,
    title: 'Show the membrane',
    category,
    effect: 'commit',
    params: Params.show,
    async run(args, run, signal, options) {
      if (args.visible === false) return hide.run({ structure: args.structure }, run, signal, options);
      const { name, engine, s, part } = structureOf(args.structure);
      const node = membraneRef(engine, args.structure);
      if (node)
        return setCellVisible(engine, node, true)
          ? { changed: true, message: `Showed the membrane of "${name}"` }
          : { changed: false, message: `"${name}" already shows its membrane` };
      // computed before anything is written: stopped, it leaves nothing
      if (!(await compute(part, s, signal))) throw cannotPlace(name);
      const r = await placeAndShow(args.structure, undefined, signal);
      return { changed: true, message: `Showed the membrane of "${name}", ${r.thickness} Å thick` };
    },
  };

  const fit: StructCommand<FitArgs> = {
    id: Ids.fit,
    title: 'Fit the membrane',
    category,
    effect: 'commit',
    params: Params.fit,
    async run(args, _run, signal) {
      const { structure, ...given } = args;
      const { name, engine, s } = structureOf(structure);
      const settings = { ...PD.getDefaultValues(ANVILParams), ...given } as ANVILProps;
      const now = settingsOf(engine, structure);
      if (
        isShown(engine, membraneRef(engine, structure)) &&
        MembraneOrientationProvider.get(s.root).value &&
        PD.areEqual(ANVILParams, now, settings)
      )
        return { changed: false, message: `The membrane of "${name}" is already fitted with these settings` };
      const r = await placeAndShow(structure, settings, signal);
      return { changed: true, message: `Fitted the membrane of "${name}", ${r.thickness} Å thick` };
    },
  };

  const look: StructCommand<LookArgs> = {
    id: Ids.look,
    title: 'Set how the membrane looks',
    category,
    effect: 'commit',
    coalesce: Ids.look,
    params: Params.look,
    async run(args) {
      const { name, engine } = structureOf(args.structure);
      const ref = membraneRef(engine, args.structure);
      const old = lookOf(engine, ref);
      if (!ref || !old) throw codedError('struct.properties.failed', `"${name}" has no membrane drawn: show it first`);
      const visuals = new Set(old.visuals);
      if (args.planes !== undefined) visuals[args.planes ? 'add' : 'delete']('bilayer-planes');
      if (args.rims !== undefined) visuals[args.rims ? 'add' : 'delete']('bilayer-rims');
      if (!visuals.size)
        throw codedError('struct.representation.bad-value', 'That would show neither planes nor rims: hide it instead');
      const next: MembraneOrientationProps = {
        ...old,
        visuals: (['bilayer-planes', 'bilayer-rims'] as const).filter((x) => visuals.has(x)),
        dashedLines: args.dashed ?? old.dashedLines,
        color: (args.color ?? old.color) as MembraneOrientationProps['color'],
        sectorOpacity: args.opacity ?? old.sectorOpacity,
        radiusFactor: args.radius ?? old.radiusFactor,
      };
      if (!(await updateCellParams(engine, ref, next)))
        return { changed: false, message: `The membrane of "${name}" already looks so` };
      return { changed: true, message: `Changed how the membrane of "${name}" looks` };
    },
  };

  const info: StructCommand<StructureArgs, MembraneInfo> = {
    id: Ids.info,
    title: 'Describe the membrane',
    category,
    effect: 'read',
    params: Params.structure,
    async run(args, _run, signal) {
      const { name, engine, s, part } = structureOf(args.structure);
      const m = await compute(part, s, signal);
      if (!m) throw cannotPlace(name);
      const selection = await engine.runTask(
        Task.create('Membrane residues', (runtime) => isTransmembrane.getSelection(engine, runtime, s)),
      );
      const embedded = StructureSelection.isEmpty(selection)
        ? 0
        : StructureSelection.unionStructure(selection).polymerResidueCount;
      const data: MembraneInfo = {
        thickness: round(thicknessOf(m)),
        radius: round(m.radius),
        // in the structure's frame: a moved one's (its conformation transform), where it is drawn
        normal: v3(Vec3.transformDirection(Vec3(), m.normalVector, s.coordinateSystem.matrix), 3),
        center: v3(Vec3.transformMat4(Vec3(), m.centroid, s.coordinateSystem.matrix), 1),
        embeddedResidues: embedded,
        settings: { ...MembraneOrientationProvider.props(s.root) },
      };
      return {
        data,
        changed: false,
        message: `The membrane of "${name}": ${data.thickness} Å thick, normal (${data.normal.join(', ')}), ${residues(embedded)} in it`,
      };
    },
  };

  const selectEmbedded: StructCommand<StructureArgs> = {
    id: Ids.selectEmbedded,
    title: 'Select residues embedded in the membrane',
    category,
    effect: 'view',
    params: Params.structure,
    async run(args, _run, signal, options) {
      const { name, s, part } = structureOf(args.structure);
      // the symbol reads the computed membrane: computed first (local)
      if (!(await compute(part, s, signal))) throw cannotPlace(name);
      const r = await ctx.commands.run(
        'selection.set',
        { target: { structures: [args.structure], select: { expression: isTransmembrane.expression } } },
        { quiet: true, signal, ...(options?.origin ? { origin: options.origin } : {}) },
      );
      if (!r.ok) throw codedError('struct.properties.failed', r.message);
      return { data: r.value, changed: false, message: r.message };
    },
  };

  // the membrane node's params edited by path (the inspector's full form over its node: plugin › Scene › Kinds)
  const set: StructCommand<SetArgs> = {
    id: Ids.set,
    title: 'Set the membrane',
    category,
    effect: 'commit',
    needs: ['loaded-structure'],
    coalesce: Ids.set,
    params: Params.set,
    async run(args) {
      const node = models.scene.get(args.ref);
      const m = Models.get(models);
      const cell = m?.part.engine.state.data.cells.get(args.ref);
      if (!m || !node || node.kind !== MembraneKind || !cell)
        throw codedError('struct.scene.not-found', `No membrane '${args.ref}'`);
      const next = setParamPath(
        cell.transform.params as object,
        currentDefinition(m.part.engine, args.ref),
        args.path,
        args.value,
        { noPath: 'struct.representation.no-path', badValue: 'struct.representation.bad-value' },
      );
      if (!(await updateCellParams(m.part.engine, args.ref, next)))
        return { changed: false, message: `'${node.label}' already has its ${args.path} so` };
      return { changed: true, message: `'${node.label}': ${args.path} set` };
    },
  };

  return [computed, show, hide, remove, look, fit, info, selectEmbedded, set] as StructCommand[];
}

/**
 * The membrane's scene kind (plugin › Scene › Kinds): its node under its structure's Other group, not a root shape;
 * its params edited in the inspector's full form (`anvil.set`). Registered while the part is loaded.
 */
const MembraneSceneKind: SceneKind = {
  kind: MembraneKind,
  group: 'other',
  match: (c) => c.transformer === MembraneOrientation3D.id,
  parent: (c) => c.structureRef ?? 'skip-to-parent',
  label: (c) => c.objectLabel,
  update: Ids.set,
};

/** ANVIL, loaded: what the stub (`Anvil`) declares. */
export const AnvilLoaded: StructExtension = {
  id: AnvilId,
  title: 'Membrane orientation',
  engineHook({ engine, registrar, models }) {
    registrar.registryEntry({ structure: { representations: [MembraneOrientationRepresentationProvider] } });
    DefaultQueryRuntimeTable.addCustomProp(MembraneOrientationProvider.descriptor);
    registrar.add(() => DefaultQueryRuntimeTable.removeCustomProp(MembraneOrientationProvider.descriptor));
    engine.customStructureProperties.register(MembraneOrientationProvider, false);
    registrar.add(() => engine.customStructureProperties.unregister(PropName));
    const part: EnginePart = { engine, revision: new State(0) };
    Engines.set(models, part);
    const sub = engine.state.data.events.changed.subscribe(() => {
      Models.get(models)?.prune();
      bump(part);
    });
    // hidden or shown is no change of the tree
    const eye = engine.state.data.events.cell.stateUpdated.subscribe(() => bump(part));
    registrar.add(() => {
      eye.unsubscribe();
      sub.unsubscribe();
      Engines.delete(models);
      Models.delete(models);
    });
  },
  models(ctx) {
    const part = Engines.get(ctx.models);
    if (!part) throw codedError('struct.extension.failed', 'ANVIL has no engine');
    const model = new Model(part);
    Models.set(ctx.models, model);
    return { membrane: model };
  },
  commands,
  sequenceTracks: [MembraneTrack],
  init: (ctx) => ctx.models.scene.registerKind(MembraneSceneKind),
  session: { transformers: [MembraneOrientation3D as never] },
};
