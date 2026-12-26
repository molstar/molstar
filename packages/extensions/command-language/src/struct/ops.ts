/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Sphere3D } from '@molstar/core/math/geometry';
import type { State as EngineState, StateObjectCell } from '@molstar/core/state';
import type { Structure, StructureElement } from '@molstar/model/model/structure';
import type { Ref, StructResult, StructRunOptions, Target } from '@molstar/struct-plugin';
import { ensureLookNames, type StructSceneModel } from '@molstar/struct-plugin/extension';
import { DialectFacts } from '../language/dialect.js';
import type { Sel } from '../language/ir.js';
import { selectionOn } from '../language/selection.js';
import { atomCount, compactExpression, componentLoci, lociOf } from './atoms.js';
import { type NamesModel, objectsOf, type StructObject } from './names.js';

// What the Struct* host's parts share (_spec §11.1): the group's runs (every change is a Struct* command run in
// `script.run`'s group, so it joins its one step), the names, and reads of the engine's tree (the extension's engine
// hook, its only route to the engine: plugin › Extensions › Engine hook). The tree is read, never written: the scene
// model is derived once a group's transaction ends, the tree is what the runs before left.

export class HostFailure extends Error {
  constructor(
    message: string,
    readonly hint?: string,
  ) {
    super(message);
  }
}

/** The engine as the host reads it: its data tree. */
export interface EngineTree {
  readonly state: { readonly data: EngineState };
}

/** A run by id in the group (its scope's `run`). */
export type RunInGroup = (id: string, args?: object, options?: StructRunOptions) => Promise<StructResult>;

/** A selection's atoms on one structure. */
export interface Where {
  readonly object: string;
  readonly ref: Ref;
  readonly data: Structure;
  readonly loci: StructureElement.Loci;
}

/** A representation in the tree: its ref, its type and params. */
export interface TreeRepresentation {
  readonly ref: Ref;
  readonly type: string;
  readonly params: RepresentationParams;
}

export interface RepresentationParams {
  readonly type?: { readonly name: string; readonly params?: Readonly<Record<string, unknown>> };
  readonly colorTheme?: { readonly name: string; readonly params?: Readonly<Record<string, unknown>> };
  readonly sizeTheme?: { readonly name: string; readonly params?: Readonly<Record<string, unknown>> };
}

/** A component in the tree, its representations in tree order. */
export interface TreeComponent {
  readonly ref: Ref;
  readonly label: string;
  readonly data: Structure | undefined;
  readonly representations: readonly TreeRepresentation[];
}

const ComponentTransformer = 'ms-plugin.structure-component';
const RepresentationTransformer = 'ms-plugin.structure-representation-3d';

/** A target of a selection's part on one structure: its own MolQL there (no second parse). */
export function targetOf(sel: Sel, w: Pick<Where, 'object' | 'ref'>): Target {
  // the selection as written: what the step says (plugin › History › Step labels), not the compiled query
  return { structures: [w.ref], select: { expression: selectionOn(sel, w.object) as never }, label: sel.text };
}

/** A target of exact atoms on one structure: short MolQL by their place in the file, so it outlives the run. */
export function atomsTarget(ref: Ref, loci: StructureElement.Loci): Target {
  return { structures: [ref], select: { expression: compactExpression(loci) as never } };
}

export class Ops {
  constructor(
    readonly engine: EngineTree,
    readonly scene: StructSceneModel,
    readonly names: NamesModel,
    readonly runInGroup: RunInGroup,
    /** The composed config: the look's registry is found by it. */
    readonly config?: object,
  ) {
    this.#cells = new Set(engine.state.data.cells.keys());
  }

  /** What the runs warned of since the host last took them: the Console's warning lines. */
  readonly warnings: string[] = [];

  /** The tree's cells as the last run left them. */
  #cells: ReadonlySet<Ref>;

  /** Runs a command in the group (its step); a failure stops the command with its message. */
  async run<T = unknown>(
    id: string,
    args: object = {},
    options?: StructRunOptions,
  ): Promise<{ message: string; value: T | undefined }> {
    // quiet: the submission says what it did (its own run's message, the Console's transcript), not each command
    const r = await this.runInGroup(id, args, { ...options, quiet: true });
    if (!r.ok) throw new HostFailure(r.message, r.hint);
    this.#derive();
    // what the run warned of is a line of its own (the message says the first of them again: cut)
    const warnings = (r.value as { warnings?: readonly string[] } | undefined)?.warnings ?? [];
    this.warnings.push(...warnings);
    const said = r.message ?? '';
    const at = warnings.length ? said.indexOf(`. ${warnings[0]}`) : -1;
    return { message: at < 0 ? said : said.slice(0, at), value: r.value as T | undefined };
  }

  /** Where what is drawn is, each place once: what a view of everything frames. */
  drawn(): Sphere3D[] {
    const { cells } = this.engine.state.data;
    const at = new Map<string, Sphere3D>();
    for (const { state, transform } of cells.values()) {
      if (transform.transformer.id !== RepresentationTransformer || state.isHidden || state.isGhost) continue;
      const over = cells.get(transform.parent)?.obj?.data as Structure | undefined;
      if (!over) continue;
      const { sphere } = over.boundary;
      at.set([...sphere.center, sphere.radius].join(), sphere);
    }
    return [...at.values()];
  }

  /** A run whose outcome is its caller's to read (an added function's): what it made is derived all the same. */
  async outcome(id: string, args: object, options?: StructRunOptions): Promise<StructResult> {
    const r = await this.runInGroup(id, args, { ...options, quiet: true });
    this.#derive();
    return r;
  }

  /**
   * The cells a run made or removed derived into the scene now (plugin › Scene, `deriveNow`): a group's engine updates
   * reach the scene at its transaction's end, and the next command names what the one before made (a component's ref).
   */
  #derive(): void {
    const cells = this.engine.state.data.cells;
    const now = new Set<Ref>(cells.keys());
    const changed: Ref[] = [];
    for (const ref of now) if (!this.#cells.has(ref)) changed.push(ref);
    for (const ref of this.#cells) if (!now.has(ref)) changed.push(ref);
    this.#cells = now;
    if (changed.length) this.scene.deriveNow(changed);
  }

  /** The document gone back to (a mark): what is other than it was derived into the scene, as after a run. */
  async goBack(work: () => Promise<boolean>): Promise<boolean> {
    const cells = () => new Map([...this.engine.state.data.cells].map(([ref, c]) => [ref as Ref, c.transform]));
    const before = cells();
    const isBack = await work();
    const after = cells();
    const changed = [...new Set([...before.keys(), ...after.keys()])].filter((r) => before.get(r) !== after.get(r));
    this.#cells = new Set(after.keys());
    if (changed.length) this.scene.deriveNow(changed);
    return isBack;
  }

  /** Representation types and color themes registered on demand (the look's registry: plugin › Themes › On demand). */
  async ensureNames(names: { representations?: readonly string[]; colorThemes?: readonly string[] }): Promise<void> {
    if (this.config) await ensureLookNames(this.config, names);
  }

  objects(): StructObject[] {
    return objectsOf(this.scene, this.names.value).filter((o) => !!this.structureData(o.ref));
  }

  /** The structure's data as the tree holds it now. */
  structureData(ref: Ref): Structure | undefined {
    const data = this.engine.state.data.cells.get(ref)?.obj?.data as Structure | undefined;
    return data && typeof (data as Structure).elementCount === 'number' ? data : undefined;
  }

  /** The structure ref of an object. */
  ref(object: string): Ref {
    const lower = object.toLowerCase();
    const o = this.objects().find((x) => x.name.toLowerCase() === lower);
    if (!o) {
      const all =
        this.objects()
          .map((x) => x.name)
          .join(', ') || 'none';
      throw new HostFailure(`There is no object '${object}'.`, `Objects: ${all}.`);
    }
    return o.ref;
  }

  /** A selection's atoms on each structure where it selects some. */
  where(sel: Sel): Where[] {
    const out: Where[] = [];
    for (const o of this.objects()) {
      const data = this.structureData(o.ref);
      if (!data) continue;
      const loci = lociOf(sel, o.name, data);
      if (atomCount(loci) > 0) out.push({ object: o.name, ref: o.ref, data, loci });
    }
    return out;
  }

  /** As `where`, failing when the selection selects nothing anywhere. */
  some(sel: Sel): Where[] {
    const w = this.where(sel);
    if (!w.length) {
      this.needLoaded(sel);
      throw new HostFailure(`'${sel.text}' selects nothing.`, 'Check the selection.');
    }
    return w;
  }

  /** Fails where nothing is loaded for a selection to be of, saying how to load. */
  needLoaded(sel: Sel): void {
    if (this.objects().length) return;
    throw new HostFailure(
      `'${sel.text}' selects nothing: nothing is loaded.`,
      `Load a structure first: ${DialectFacts[sel.dialect].entry}.`,
    );
  }

  /** A structure's components and their representations, in tree order (under it, through its decorators). */
  components(structure: Ref): TreeComponent[] {
    const state = this.engine.state.data;
    const out: TreeComponent[] = [];
    const visit = (ref: Ref) => {
      const children = state.tree.children.get(ref);
      if (!children) return;
      children.forEach((child: Ref) => {
        const cell = state.cells.get(child);
        if (!cell) return;
        const transformer = cell.transform.transformer.id;
        if (transformer === ComponentTransformer) {
          out.push(this.#component(cell));
          return;
        }
        // through a decorator (the structure's properties node, the conformation transform), never into another
        // structure's subtree
        if (cell.transform.transformer.definition.isDecorator) return visit(child);
        if (cell.obj?.data && cell.obj.data === state.cells.get(ref)?.obj?.data) return;
        if (/transform|conformation/.test(transformer)) visit(child);
      });
    };
    visit(structure);
    return out;
  }

  #component(cell: StateObjectCell): TreeComponent {
    const state = this.engine.state.data;
    const representations: TreeRepresentation[] = [];
    state.tree.children.get(cell.transform.ref)?.forEach((child: Ref) => {
      const c = state.cells.get(child);
      if (!c || c.transform.transformer.id !== RepresentationTransformer) return;
      const params = (c.transform.params ?? {}) as RepresentationParams;
      representations.push({ ref: child, type: params.type?.name ?? '', params });
    });
    const params = cell.transform.params as { label?: string } | undefined;
    return {
      ref: cell.transform.ref,
      label: params?.label || cell.obj?.label || '',
      data: cell.obj?.data as Structure | undefined,
      representations,
    };
  }

  /** A component's atoms on its structure. */
  componentAtoms(c: TreeComponent, parent: Structure): StructureElement.Loci {
    return componentLoci(c.data, parent);
  }
}

export const count = (where: readonly Where[]) => where.reduce((n, w) => n + atomCount(w.loci), 0);
