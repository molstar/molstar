/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// SB NCBR's partial charges in Struct* (the package's `_spec`, Plugin part, Partial charges): the hover line (v5's
// "Atom charge" or "Residue charge"), the charge sets read from the file and the set the theme and the line read, kept
// in the model's custom-properties node (so undo and sessions carry it). Read from the file: nothing is fetched.

import { OrderedSet } from '@molstar/core/data/int';
import { type StateTransform, StateTransformer } from '@molstar/core/state';
import { Task } from '@molstar/core/task';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Model } from '@molstar/model/model/structure';
import { StructureElement, StructureProperties } from '@molstar/model/model/structure';
import { codedError, type StructCommand, type StructExtensionContext } from '@molstar/struct-plugin';
import type { StructEngineContext } from '@molstar/struct-plugin/extensions/types';
import type { LabelProvider } from '@molstar/struct-plugin/models/hover-labels';
import {
  hasPartialChargesCategories,
  SbNcbrPartialChargesPropertyProvider as Charges,
} from '../partial-charges/property.js';
import {
  type ChargeSet,
  ChargeLabelId,
  SbNcbrCommandIds as Ids,
  type SetChargeSetArgs,
  type StructureArgs,
} from './types.js';

export type Engine = StructEngineContext['engine'];

/** The engine of each plugin the part is loaded in (the hook's), by its models. */
export const Engines = new WeakMap<object, Engine>();

const PropName = Charges.descriptor.name;
const ModelPropertiesTransformer = 'ms-plugin.custom-model-properties';
const ModelTransformer = 'ms-plugin.model-from-trajectory';

/** Reads a model's charges from its file (local, once a model: the property caches them). */
export async function readCharges(engine: Engine, model: Model) {
  if (Charges.get(model).value) return Charges.get(model).value;
  await engine.runTask(
    Task.create('Partial charges', (runtime) =>
      Charges.attach({ runtime, assetManager: engine.managers.asset, errorContext: engine.errorContext }, model),
    ),
  );
  return Charges.get(model).value;
}

/** What a read of the charges runs with: the file only (no assets read), synchronously. */
const Local = { runtime: SyncRuntimeContext, assetManager: new DefaultAssetManager() };

/**
 * v5's line: the hovered atom's charge, or its residue's for more than one atom (v5's by the picking granularity), of
 * the set read. A model's charges read at its first hover (from the file, at once), the line from the next one.
 */
export const ChargeLabel: LabelProvider = {
  id: ChargeLabelId,
  priority: 5,
  line(_t, ctx) {
    const loci = ctx.loci();
    if (!loci || loci.elements.length === 0) return undefined;
    const model = loci.structure.model;
    if (!hasPartialChargesCategories(model)) return undefined;
    const data = Charges.get(model).value;
    if (!data) {
      void Charges.attach(Local, model).catch(() => {});
      return undefined;
    }
    const e = loci.elements[0];
    const loc = StructureElement.Location.create(
      loci.structure,
      e.unit,
      e.unit.elements[OrderedSet.getAt(e.indices, 0)],
    );
    const atomId = StructureProperties.atom.id(loc);
    const typeId = Charges.props(model).typeId;
    const atom = StructureElement.Loci.size(loci) === 1;
    const charge = atom
      ? data.typeIdToAtomIdToCharge.get(typeId)?.get(atomId)
      : data.typeIdToResidueToCharge.get(typeId)?.get(atomId);
    return { text: `${atom ? 'Atom' : 'Residue'} charge: ${charge?.toFixed(4) ?? 'undefined'}`, format: 'text' };
  },
};

/** The model cell a structure is made from (its nearest model ancestor). */
function modelCell(engine: Engine, ref: string): StateTransform | undefined {
  const tree = engine.state.data.tree;
  let t = tree.transforms.get(ref);
  while (t && t.transformer.id !== ModelTransformer) t = tree.transforms.get(t.parent);
  return t;
}

/** The model's custom-properties node (a decorator right under it). */
function propertiesNode(engine: Engine, modelRef: string): StateTransform | undefined {
  const tree = engine.state.data.tree;
  let found: StateTransform | undefined;
  tree.children.get(modelRef).forEach((c) => {
    const t = tree.transforms.get(c);
    if (t?.transformer.id === ModelPropertiesTransformer) found = t;
  });
  return found;
}

type PropertiesParams = { autoAttach: string[]; properties: Record<string, unknown> };

/** The models whose set a command changed, by their model cell: what `followSets` keeps in step with the tree. */
const Changed = new WeakMap<Engine, Map<string, Model>>();

/** The set the tree holds for a model: its custom-properties node's, else v5's default (set 1, or the file's first). */
function setInTree(engine: Engine, modelRef: string, model: Model): number {
  const p = propertiesNode(engine, modelRef)?.params as PropertiesParams | undefined;
  const own = (p?.properties?.[PropName] as { typeId?: number } | undefined)?.typeId;
  if (own !== undefined) return own;
  // v5's default is set 1 (its params' default, which a form may have moved: not read)
  const ids = [...(Charges.get(model).value?.typeIdToMethod.keys() ?? [])];
  return ids.length === 0 || ids.includes(1) ? 1 : ids[0];
}

/**
 * Keeps the set a model reads in step with the tree (an undo takes the node's set back, or the node itself, which
 * leaves the property's set as it was): at each engine update, a model whose set a command changed reads the tree's
 * again (the property only: the tree is not written). Returns its stop.
 */
export function followSets(engine: Engine): () => void {
  const sub = engine.state.data.events.changed.subscribe(() => {
    const models = Changed.get(engine);
    if (!models) return;
    for (const [ref, model] of models) {
      if (!engine.state.data.cells.has(ref)) {
        models.delete(ref);
        continue;
      }
      const want = setInTree(engine, ref, model);
      if (Charges.props(model).typeId === want) continue;
      Charges.set(model, { typeId: want });
      void Charges.attach(Local, model).catch(() => {});
    }
  });
  return () => sub.unsubscribe();
}
const RepresentationTransformer = 'ms-plugin.structure-representation-3d';

export function chargeCommands(ctx: StructExtensionContext): StructCommand[] {
  const engineOf = () => {
    const e = Engines.get(ctx.models);
    if (!e) throw codedError('struct.extension.failed', 'The SB NCBR part has no engine');
    return e;
  };
  /** The structure's model, carrying charges, with the structure's label. */
  const chargedModel = (ref: string) => {
    const s = ctx.models.scene.structureData(ref);
    if (!s) throw codedError('struct.scene.not-found', `No structure '${ref}'`, undefined, undefined, { ref });
    const name = ctx.models.scene.node(ref).value?.label ?? ref;
    if (!hasPartialChargesCategories(s.model))
      throw codedError('struct.properties.not-applicable', `"${name}" carries no partial charges in its file`);
    return { model: s.model, name };
  };
  const setsOf = async (engine: Engine, model: Model): Promise<ChargeSet[]> => {
    const data = await readCharges(engine, model);
    const current = Charges.props(model).typeId;
    return [...(data?.typeIdToMethod ?? [])].map(([id, method]) => ({ id, method, current: id === current }));
  };

  const chargeSets: StructCommand<StructureArgs, readonly ChargeSet[]> = {
    id: Ids.chargeSets,
    title: 'List the charge sets',
    category: 'Partial charges',
    effect: 'read',
    params: () => ({ structure: PD.Text('') }),
    async run(args) {
      const { model, name } = chargedModel(args.structure);
      const data = await setsOf(engineOf(), model);
      const now = data.find((s) => s.current);
      return {
        data,
        changed: false,
        message: `"${name}" has ${data.length} charge set${data.length === 1 ? '' : 's'}${now ? `; read: ${now.method}` : ''}`,
      };
    },
  };

  const setChargeSet: StructCommand<SetChargeSetArgs> = {
    id: Ids.setChargeSet,
    title: 'Set the charge set',
    category: 'Partial charges',
    effect: 'commit',
    params: () => ({ structure: PD.Text(''), set: PD.Numeric(1, { min: 1, step: 1 }) }),
    async run(args) {
      const engine = engineOf();
      const { model, name } = chargedModel(args.structure);
      const sets = await setsOf(engine, model);
      const set = sets.find((s) => s.id === args.set);
      if (!set)
        throw codedError(
          'struct.properties.not-applicable',
          `"${name}" has no charge set ${args.set}: give ${sets.map((s) => s.id).join(', ')}`,
        );
      if (set.current) return { changed: false, message: `"${name}" already reads ${set.method}` };
      const modelRef = modelCell(engine, args.structure);
      if (!modelRef) throw codedError('struct.scene.not-found', `No model of "${name}"`);
      const values = { typeId: set.id };
      const b = engine.state.data.build();
      const node = propertiesNode(engine, modelRef.ref);
      if (node) {
        const p = node.params as PropertiesParams;
        b.to(node.ref).update({
          autoAttach: p.autoAttach.filter((n) => n !== PropName),
          properties: { ...p.properties, [PropName]: values },
        } as never);
      } else {
        const defaults = PD.getDefaultValues(engine.customModelProperties.getParams(model)) as PropertiesParams;
        b.to(modelRef.ref).apply(
          StateTransformer.get(ModelPropertiesTransformer) as never,
          {
            autoAttach: defaults.autoAttach.filter((n) => n !== PropName),
            properties: { ...defaults.properties, [PropName]: values },
          } as never,
        );
      }
      let changed = Changed.get(engine);
      if (!changed) Changed.set(engine, (changed = new Map()));
      changed.set(modelRef.ref, model);
      await b.commit({ revertOnError: true });
      // the set's charges read again (the node's set cleared them): the line has them at once
      await readCharges(engine, model);
      // what is colored by the charges drawn again with the set (the theme reads it when it is made)
      const reprs = engine.state.data.selectQ((q) =>
        q
          .byRef(args.structure)
          .subtree()
          .filter((c) => c.transform.transformer.id === RepresentationTransformer),
      );
      const colored = reprs.filter(
        (c) =>
          (c.transform.params as { colorTheme?: { name?: string } }).colorTheme?.name === 'sb-ncbr-partial-charges',
      );
      if (colored.length) {
        const r = engine.state.data.build();
        for (const c of colored) {
          const p = c.transform.params as { colorTheme: { name: string; params: object } };
          r.to(c.transform.ref).update({ ...p, colorTheme: { ...p.colorTheme, params: { ...p.colorTheme.params } } });
        }
        await r.commit();
      }
      return { changed: true, message: `"${name}" reads ${set.method}` };
    },
  };
  return [chargeSets, setChargeSet] as StructCommand[];
}
