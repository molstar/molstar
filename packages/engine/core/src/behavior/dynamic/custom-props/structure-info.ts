/**
 * Copyright (c) 2020-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { PluginBehavior } from '../../behavior.js';
import type { PluginContext } from '../../../context.js';
import { Structure, Model } from '@molstar/model/model/structure';
import { PluginStateObject } from '@molstar/engine/state/objects';
import { StateSelection, StateObject, type StateObjectCell, StateTransform } from '@molstar/core/state';

/** What the themes color a root model or structure by among the others. */
export interface StructureNumbers {
  readonly index: number;
  /** A model's: how many chains there are before its own. */
  readonly offset?: Model.AsymIdOffset;
}

/** The numbers of a scene, by ref. */
export interface SavedStructureNumbers {
  readonly numbers: ReadonlyMap<string, StructureNumbers>;
  /** The pictures drawn before their structure had numbers: in the colors of the first one. */
  readonly asFirst: readonly string[];
}

/** How a plugin's `StructureInfo` numbers, for a host to say. */
export interface StructureNumbering {
  /**
   * Off (as v5): at the end of the update that makes them, so what is drawn in the same update is colored as the first.
   * On: each as soon as it is made, before it is drawn, so several made in one update are colored as ones made after
   * another; and one that went and is made again (an undo) has the numbers it had, where its index is free, a picture
   * that was drawn before there were any the colors it had. An update of a published scene (`isPublished`) is as v5's.
   */
  isEarly: boolean;
  /** Those of the roots there are; `isPlain`: made again in their order, they get the same. */
  open(): SavedStructureNumbers & { readonly isPlain: boolean };
  /** A saved session's, for the cells that come; those it says nothing of are numbered anew. */
  bringBack(saved: SavedStructureNumbers, cells: Iterable<{ readonly ref: string; readonly version: string }>): void;
  /**
   * The root structures `refs` are being made again under other refs: until the returned call, those made take their
   * places, in order (`isEarly`).
   */
  makeAgain(refs: readonly string[]): () => void;
}

const Numberings = new WeakMap<PluginContext, StructureNumbering>();

export function structureNumbering(plugin: PluginContext): StructureNumbering {
  let n = Numberings.get(plugin);
  if (!n)
    Numberings.set(
      plugin,
      (n = {
        isEarly: false,
        open: () => ({ numbers: new Map(), asFirst: [], isPlain: true }),
        bringBack: () => {},
        makeAgain: () => () => {},
      }),
    );
  return n;
}

/** The numbers of the root models, or of the root structures, by ref: the highest and what is free without a walk. */
class Places {
  private readonly of = new Map<string, StructureNumbers>();
  /** How many have each index (two cells may hold one model). */
  private readonly count = new Map<number, number>();
  private highest: number | undefined = -1;

  get(ref: string) {
    return this.of.get(ref);
  }

  set(ref: string, n: StructureNumbers) {
    if (this.of.get(ref)?.index !== n.index) {
      this.delete(ref);
      this.count.set(n.index, (this.count.get(n.index) ?? 0) + 1);
      if (this.highest !== undefined && n.index > this.highest) this.highest = n.index;
    }
    this.of.set(ref, n);
  }

  delete(ref: string) {
    const n = this.of.get(ref);
    if (!n) return;
    this.of.delete(ref);
    const left = this.count.get(n.index)! - 1;
    if (left) this.count.set(n.index, left);
    else {
      this.count.delete(n.index);
      if (n.index === this.highest) this.highest = undefined;
    }
  }

  get max() {
    if (this.highest === undefined) {
      this.highest = -1;
      for (const index of this.count.keys()) if (index > this.highest) this.highest = index;
    }
    return this.highest;
  }

  /** Whether another than `ref` has it. */
  isTaken(index: number, ref: string) {
    return (this.count.get(index) ?? 0) > (this.of.get(ref)?.index === index ? 1 : 0);
  }
}

export const StructureInfo = PluginBehavior.create({
  name: 'structure-info-prop',
  category: 'custom-props',
  display: { name: 'Structure Info' },
  ctor: class StructureInfoHandler extends PluginBehavior.Handler {
    /**
     * The root model and structure cells (what `rootsOfType` selects: no ancestor of the same type), kept from the
     * events instead of walking the state for each created model and structure (O(structures²) otherwise), each from
     * when it is made (`pending`: the cells new in the current update whose events have not come yet). A cell's object
     * is checked when it is read.
     */
    private rootModels = new Set<string>();
    private rootStructures = new Set<string>();
    private pending = new Set<string>();

    /** Of the roots there are, kept as they come and go: a walk of them for each was O(structures²) too. */
    private modelPlaces = new Places();
    private structurePlaces = new Places();
    /** How many chains the root models have: where the next model's begin. `undefined`: to be counted. */
    private chains: Model.AsymIdOffset | undefined;

    /** Of those that went, by ref, and of a session's (`StructureNumbering.bringBack`). */
    private gone = new Map<string, StructureNumbers>();

    /** The places of structures that are being made again (`StructureNumbering.makeAgain`). */
    private again: number[] | undefined;

    private readonly numbering = structureNumbering(this.ctx);

    /** Whether the update that runs now numbers early. */
    private get isEarly() {
      return this.numbering.isEarly && !this.ctx.state.data.updateOptions?.isPublished;
    }

    /**
     * The pictures drawn before their structure had numbers, by their transform's version (the one an undo brings back)
     * with the theme they were drawn in: drawn as it is again only when that is another. Held weakly: a theme holds its
     * structure. None is kept where nothing is numbered early, so none is drawn as the first again.
     */
    private asFirst = new Map<string, WeakRef<object> | undefined>();

    /** Gives the structure of the picture that is being drawn its numbers again. */
    private endAsFirst: (() => void) | undefined;

    private drawn(cell: StateObjectCell) {
      if (!this.numbering.isEarly) return;
      const { obj } = cell;
      if (!PluginStateObject.Molecule.Structure.Representation3D.is(obj)) return;
      const { version } = cell.transform;
      const { theme } = obj.data.repr;
      if (this.endAsFirst) this.asFirst.set(version, new WeakRef(theme));
      else if (this.asFirst.get(version)?.deref() === theme) return;
      else if (obj.data.sourceData.models.some((m) => Model.AsymIdOffset.get(m).value === undefined))
        this.asFirst.set(version, new WeakRef(theme));
      else this.asFirst.delete(version);
    }

    /** One drawn as the first is drawn as the first again: its structure has the first one's numbers meanwhile. */
    private drawAsFirst(cell: StateObjectCell) {
      if (!this.isEarly || !this.asFirst.has(cell.transform.version)) return;
      const from = this.ctx.state.data.cells.get(cell.transform.parent)?.obj;
      if (!PluginStateObject.Molecule.Structure.is(from)) return;
      const { root, models } = from.data;
      const ends: (() => void)[] = [];
      const lend = <T, V>(
        property: { get(d: T): { value: V | undefined }; set(d: T, p: any, v?: V): void },
        d: T,
        first: V,
      ) => {
        const { value } = property.get(d);
        if (value === undefined) return;
        property.set(d, { value: first }, first);
        ends.push(() => property.set(d, { value }, value));
      };
      for (const m of models) {
        lend(Model.Index, m, 0);
        lend(Model.AsymIdOffset, m, { auth: 0, label: 0 });
      }
      lend(Structure.Index, root, 0);
      this.endAsFirst = () => {
        for (const end of ends) end();
        this.endAsFirst = undefined;
      };
    }

    private leave(ref: string) {
      const had = this.modelPlaces.get(ref) ?? this.structurePlaces.get(ref);
      if (!had) return;
      this.modelPlaces.delete(ref);
      this.structurePlaces.delete(ref);
      if (this.numbering.isEarly) this.gone.set(ref, had);
    }

    /** What a cell made again had, if its index is free. */
    private back(ref: string, places: Places) {
      if (!this.isEarly) return undefined;
      const had = places.get(ref) ?? this.gone.get(ref);
      if (!had) return undefined;
      this.gone.delete(ref);
      return places.isTaken(had.index, ref) ? undefined : had;
    }

    /** The place of the one that the structure `ref` is made again for. */
    private instead(ref: string) {
      if (!this.isEarly) return undefined;
      while (this.again?.length) {
        const index = this.again.shift()!;
        if (!this.structurePlaces.isTaken(index, ref)) return index;
      }
      return undefined;
    }

    /**
     * A root as soon as it is made, before what is below it (`StructureNumbering.isEarly`): the end of the update finds
     * it numbered.
     */
    private numberEarly(ref: string, obj: StateObject | undefined) {
      if (PluginStateObject.Molecule.Model.is(obj)) {
        if (Model.Index.get(obj.data).value !== undefined && Model.AsymIdOffset.get(obj.data).value) return;
      } else if (PluginStateObject.Molecule.Structure.is(obj)) {
        if (Structure.Index.get(obj.data).value !== undefined) return;
      } else return;
      this.handle(ref, obj);
      if (this.rootsOf(obj)?.has(ref)) this.setMaxIndexTo(obj, this.modelPlaces.max);
    }

    private open() {
      const out = new Map<string, StructureNumbers>();
      let offset = { auth: 0, label: 0 };
      let isPlain = true;
      const { cells } = this.ctx.state.data;
      let index = 0;
      for (const ref of this.rootModels) {
        const model = cells.get(ref)?.obj?.data as Model | undefined;
        const n = this.modelPlaces.get(ref);
        if (!model || !n) continue;
        out.set(ref, n);
        isPlain &&= n.index === index++ && n.offset?.auth === offset.auth && n.offset?.label === offset.label;
        const count = Model.AsymIdCount.get(model);
        offset = { auth: offset.auth + count.auth, label: offset.label + count.label };
      }
      index = 0;
      for (const ref of this.rootStructures) {
        const n = this.structurePlaces.get(ref);
        if (!n) continue;
        out.set(ref, n);
        isPlain &&= n.index === index++;
      }
      const asFirst: string[] = [];
      if (this.asFirst.size > 0) {
        for (const [ref, { transform, obj }] of cells) {
          if (!this.asFirst.has(transform.version)) continue;
          if (!PluginStateObject.Molecule.Structure.Representation3D.is(obj)) continue;
          const { root, models } = obj.data.sourceData;
          // (of the first one: drawn so anyway)
          if (Structure.Index.get(root).value || models.some((m) => Model.Index.get(m).value)) asFirst.push(ref);
        }
      }
      return { numbers: out, asFirst, isPlain: isPlain && !asFirst.length };
    }

    private isRoot(ref: string, type: StateObject.Type) {
      const { tree, cells } = this.ctx.state.data;
      for (let t = tree.transforms.get(ref); t && t.ref !== StateTransform.RootRef; ) {
        t = tree.transforms.get(t.parent);
        if (t && cells.get(t.ref)?.obj?.type === type) return false;
      }
      return true;
    }

    private *rootObjects<T>(roots: Set<string>, type: StateObject.Type): Generator<T> {
      const { cells } = this.ctx.state.data;
      for (const ref of roots) {
        const obj = cells.get(ref)?.obj;
        if (obj?.type === type) yield obj.data as T;
      }
    }

    private models() {
      return this.rootObjects<Model>(this.rootModels, PluginStateObject.Molecule.Model.type);
    }

    private structures() {
      return this.rootObjects<Structure>(this.rootStructures, PluginStateObject.Molecule.Structure.type);
    }

    private get asymIdOffset() {
      if (this.chains) return this.chains;
      let auth = 0;
      let label = 0;
      for (const m of this.models()) {
        const count = Model.AsymIdCount.get(m);
        const offset = Model.AsymIdOffset.get(m).value;
        if (count !== undefined && offset !== undefined) {
          auth = Math.max(auth, offset.auth + count.auth);
          label = Math.max(label, offset.label + count.label);
        }
      }
      this.chains = { auth, label };
      return this.chains;
    }

    /** The max model index last set. */
    private maxIndex = -1;

    /**
     * At the end of an update, over the roots, when it moved the max (what it made has it since it was made): only a
     * root model does. Per component it made `repr:auto` over N structures O(N²) (perf audit 2, 10/P4), and per model N
     * models of one update.
     */
    private setMaxIndices() {
      const value = this.modelPlaces.max;
      if (value === this.maxIndex) return;
      this.maxIndex = value;
      this.setModelMaxIndex(value);
      this.setStructureMaxIndex(value);
    }

    private rootsOf(obj: StateObject | undefined) {
      if (PluginStateObject.Molecule.Model.is(obj)) return this.rootModels;
      if (PluginStateObject.Molecule.Structure.is(obj)) return this.rootStructures;
      return undefined;
    }

    /** a created or updated object below another of its type (a component, a decorator) is not one of the roots */
    private trackIfRoot(ref: string, obj: StateObject | undefined) {
      const roots = this.rootsOf(obj);
      if (!roots || roots.has(ref) || !this.isRoot(ref, obj!.type)) return;
      roots.add(ref);
      // (one model may be another cell's too, or have been one's that went: its index is not free)
      if (PluginStateObject.Molecule.Model.is(obj)) {
        const index = Model.Index.get(obj.data).value;
        if (index !== undefined) this.placeModel(ref, obj.data, index, Model.AsymIdOffset.get(obj.data).value);
      } else if (PluginStateObject.Molecule.Structure.is(obj)) {
        const index = Structure.Index.get(obj.data).value;
        if (index !== undefined) this.structurePlaces.set(ref, { index });
      }
    }

    private placeModel(ref: string, model: Model, index: number, offset: Model.AsymIdOffset | undefined) {
      this.modelPlaces.set(ref, { index, offset });
      if (!this.chains || !offset) return;
      const count = Model.AsymIdCount.get(model);
      if (!count) return;
      const { auth, label } = this.chains;
      this.chains = {
        auth: Math.max(auth, offset.auth + count.auth),
        label: Math.max(label, offset.label + count.label),
      };
    }

    /** whatever the object was (an update in place to a Null object carries no old one) */
    private untrack(ref: string) {
      if (this.rootModels.delete(ref)) this.chains = undefined;
      this.rootStructures.delete(ref);
    }

    private setModelMaxIndex(value: number) {
      for (const m of this.models()) {
        if (Model.MaxIndex.get(m).value !== value) {
          Model.MaxIndex.set(m, { value }, value);
        }
      }
    }

    private setStructureMaxIndex(value: number) {
      for (const s of this.structures()) {
        if (Structure.MaxIndex.get(s).value !== value) {
          Structure.MaxIndex.set(s, { value }, value);
        }
      }
    }

    private setMaxIndexOf(obj: StateObject) {
      const { max: value } = this.modelPlaces;
      if (value < 0) return;
      this.setMaxIndexTo(obj, value);
    }

    private setMaxIndexTo(obj: StateObject, value: number) {
      if (PluginStateObject.Molecule.Model.is(obj)) {
        if (Model.MaxIndex.get(obj.data).value !== value) Model.MaxIndex.set(obj.data, { value }, value);
      } else if (PluginStateObject.Molecule.Structure.is(obj) && obj.data.parent === undefined) {
        if (Structure.MaxIndex.get(obj.data).value !== value) Structure.MaxIndex.set(obj.data, { value }, value);
      }
    }

    private handleModel(ref: string, model: Model, oldModel?: Model) {
      let index = Model.Index.get(model).value;
      let offset = Model.AsymIdOffset.get(model).value;
      const old = oldModel && Model.Index.get(oldModel).value;
      const had = index === undefined && old === undefined ? this.back(ref, this.modelPlaces) : undefined;
      if (index === undefined) {
        index = old ?? had?.index ?? this.modelPlaces.max + 1;
        Model.Index.set(model, { value: index }, index);
      }

      if (offset === undefined) {
        const oldOffset = oldModel && Model.AsymIdOffset.get(oldModel).value;
        offset = oldOffset ?? had?.offset ?? { ...this.asymIdOffset };
        Model.AsymIdOffset.set(model, { value: offset }, offset);
      }
      this.placeModel(ref, model, index, offset);
    }

    private handleStructure(ref: string, structure: Structure, oldStructure?: Structure) {
      if (structure.parent !== undefined) return;
      let index = Structure.Index.get(structure).value;
      if (index === undefined) {
        index = oldStructure && Structure.Index.get(oldStructure).value;
        index ??= this.back(ref, this.structurePlaces)?.index ?? this.instead(ref) ?? this.structurePlaces.max + 1;
        Structure.Index.set(structure, { value: index }, index);
      }
      this.structurePlaces.set(ref, { index });
    }

    private handle(
      ref: string,
      obj: StateObject<any, StateObject.Type<any>>,
      oldObj?: StateObject<any, StateObject.Type<any>>,
    ) {
      if (PluginStateObject.Molecule.Structure.is(obj)) {
        const transform = this.ctx.state.data.tree.transforms.get(ref);
        if (!transform.transformer.definition.isDecorator && obj.data.parent === undefined) {
          this.handleStructure(ref, obj.data, oldObj?.data);
        }
      } else if (PluginStateObject.Molecule.Model.is(obj)) {
        const transform = this.ctx.state.data.tree.transforms.get(ref);
        if (!transform.transformer.definition.isDecorator) {
          this.handleModel(ref, obj.data, oldObj?.data);
        }
      }
    }

    register(): void {
      this.ctx.customModelProperties.register(Model.AsymIdOffset, true);
      this.ctx.customModelProperties.register(Model.Index, true);
      this.ctx.customModelProperties.register(Model.MaxIndex, true);
      this.ctx.customStructureProperties.register(Structure.Index, true);
      this.ctx.customStructureProperties.register(Structure.MaxIndex, true);

      // the roots already in the state (the behavior may be registered after loading)
      const { data } = this.ctx.state;
      for (const c of data.select(StateSelection.Generators.rootsOfType(PluginStateObject.Molecule.Model))) {
        this.trackIfRoot(c.transform.ref, c.obj);
      }
      for (const c of data.select(StateSelection.Generators.rootsOfType(PluginStateObject.Molecule.Structure))) {
        this.trackIfRoot(c.transform.ref, c.obj);
      }
      // what a root structure created before the next root model is given
      this.maxIndex = this.modelPlaces.max;

      this.numbering.open = () => this.open();
      this.numbering.bringBack = ({ numbers, asFirst }, cells) => {
        const first = new Set(asFirst);
        for (const { ref, version } of cells) {
          const n = numbers.get(ref);
          if (n) this.gone.set(ref, n);
          else this.gone.delete(ref);
          if (first.has(ref)) this.asFirst.set(version, undefined);
        }
      };
      this.numbering.makeAgain = (refs) => {
        const again = refs.flatMap((ref) => this.structurePlaces.get(ref)?.index ?? []);
        this.again = again;
        return () => {
          if (this.again === again) this.again = undefined;
        };
      };
      this.subscribeObservable(data.events.cell.stateUpdated, ({ ref, cell }) => {
        if (cell.status === 'processing') {
          this.drawAsFirst(cell);
          return;
        }
        if (cell.status === 'ok') {
          this.drawn(cell);
          this.trackIfRoot(ref, cell.obj);
          if (this.isEarly) this.numberEarly(ref, cell.obj);
        }
        this.endAsFirst?.();
      });

      this.subscribeObservable(data.events.cell.created, (o) => this.pending.add(o.ref));
      // After the object events of an update: a cell with an object and no event (its update threw after making it)
      // stays a root as the walk would see it; a failed cell has no object.
      this.subscribeObservable(data.events.changed, () => {
        for (const ref of this.pending) this.trackIfRoot(ref, data.cells.get(ref)?.obj);
        this.pending.clear();
        this.setMaxIndices();
      });
      this.subscribeObservable(data.events.cell.removed, (o) => {
        this.pending.delete(o.ref);
        this.untrack(o.ref);
      });

      this.subscribeObservable(data.events.object.created, (o) => {
        this.pending.delete(o.ref);
        this.trackIfRoot(o.ref, o.obj);
        this.handle(o.ref, o.obj);
        // A root takes the max (that of all is set at the end of the update, if a model moved it); anything else (a
        // component, a decorator, a representation) has none.
        if (this.rootsOf(o.obj)?.has(o.ref)) this.setMaxIndexTo(o.obj, this.modelPlaces.max);
      });

      this.subscribeObservable(data.events.object.removed, (o) => {
        this.leave(o.ref);
        this.untrack(o.ref);
      });

      this.subscribeObservable(data.events.object.updated, (o) => {
        this.untrack(o.ref);
        this.trackIfRoot(o.ref, o.obj);
        // (replaced by a Null object, or below another of its type now)
        if (!this.rootsOf(o.obj)?.has(o.ref)) this.leave(o.ref);
        // An in-place update gives the old data, not the old object (a structure remapped onto a trajectory's next
        // model): its index carries over all the same.
        const old = o.oldObj ?? (o.oldData !== undefined ? ({ data: o.oldData } as StateObject) : undefined);
        this.handle(o.ref, o.obj, old);
        // A model or a structure made anew or remapped in place (a trajectory frame, other params) has the max at once,
        // without a walk (before, the next created object of any kind set it).
        this.setMaxIndexOf(o.obj);
      });
    }

    unregister() {
      this.ctx.customModelProperties.unregister(Model.AsymIdOffset.descriptor.name);
      this.ctx.customModelProperties.unregister(Model.Index.descriptor.name);
      this.ctx.customModelProperties.unregister(Model.MaxIndex.descriptor.name);
      this.ctx.customStructureProperties.unregister(Structure.Index.descriptor.name);
      this.ctx.customStructureProperties.unregister(Structure.MaxIndex.descriptor.name);
    }
  },
});
