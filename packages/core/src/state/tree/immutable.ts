/**
 * Copyright (c) 2018-2025 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { HashMap, OrderedHashSet } from '../../data/immutable.js';
import { StateTransform } from '../transform.js';
import { TransientTree } from './transient.js';

export { StateTree };

/**
 * An immutable tree where each node requires a unique reference.
 * Represented as an immutable map.
 */
interface StateTree {
  readonly root: StateTransform;
  readonly transforms: StateTree.Transforms;
  readonly children: StateTree.Children;
  /** Refs to all nodes that depend on the given key */
  readonly dependencies: StateTree.Dependencies;

  asTransient(): TransientTree;
}

namespace StateTree {
  type Ref = StateTransform.Ref;

  /** No children: what a tree's edits start a node's set from */
  export const EmptyChildSet: ChildSet = OrderedHashSet.empty<Ref>();

  export interface ChildSet {
    readonly size: number;
    has(ref: Ref): boolean;
    /** Every child, in order (a callback's `false` does not stop it) */
    forEach<C>(f: (this: C, ref: Ref) => void, ctx?: C): void;
    values(): IterableIterator<Ref>;
    toArray(): Ref[];
    first(): Ref | undefined;
    asMutable(): MutableChildSet;
  }

  export interface MutableChildSet extends ChildSet {
    add(ref: Ref): MutableChildSet;
    delete(ref: Ref): MutableChildSet;
    /** A new persistent set; this one is not to be edited after */
    asImmutable(): ChildSet;
  }

  interface _Map<T> {
    readonly size: number;
    has(ref: Ref): boolean;
    /** What a tree has a ref for (`has`); undefined else */
    get(ref: Ref): T;
    asMutable(): MutableMap<T>;
  }

  export interface MutableMap<T> extends _Map<T> {
    set(ref: Ref, value: T): MutableMap<T>;
    delete(ref: Ref): MutableMap<T>;
    /** A new persistent map; this one is not to be edited after */
    asImmutable(): _Map<T>;
  }

  export interface Transforms extends _Map<StateTransform> {}
  export interface Children extends _Map<ChildSet> {}
  export interface Dependencies extends _Map<ChildSet> {}

  export interface MutableTransforms extends MutableMap<StateTransform> {}
  export interface MutableChildren extends MutableMap<MutableChildSet> {}
  export interface MutableDependencies extends MutableMap<MutableChildSet> {}

  class Impl implements StateTree {
    get root() {
      return this.transforms.get(StateTransform.RootRef)!;
    }

    asTransient(): TransientTree {
      return new TransientTree(this);
    }

    constructor(
      public transforms: Transforms,
      public children: Children,
      public dependencies: Dependencies,
    ) {}
  }

  /**
   * Create an instance of an immutable tree.
   */
  export function createEmpty(customRoot?: StateTransform): StateTree {
    const root = customRoot || StateTransform.createRoot();
    return create(
      HashMap.of<Ref, StateTransform>([[root.ref, root]]) as Transforms,
      HashMap.of<Ref, ChildSet>([[root.ref, EmptyChildSet]]) as Children,
      HashMap.empty<Ref, ChildSet>() as Dependencies,
    );
  }

  export function create(nodes: Transforms, children: Children, dependencies: Dependencies): StateTree {
    return new Impl(nodes, children, dependencies);
  }

  type VisitorCtx = {
    tree: StateTree;
    state: any;
    f: (node: StateTransform, tree: StateTree, state: any) => boolean | undefined | void;
  };

  function _postOrderFunc(this: VisitorCtx, c: Ref | undefined) {
    _doPostOrder(this, this.tree.transforms.get(c!)!);
  }
  function _doPostOrder(ctx: VisitorCtx, root: StateTransform) {
    const children = ctx.tree.children.get(root.ref);
    if (children && children.size) {
      children.forEach(_postOrderFunc, ctx);
    }
    ctx.f(root, ctx.tree, ctx.state);
  }

  /**
   * Visit all nodes in a subtree in "post order", meaning leafs get visited first.
   */
  export function doPostOrder<S>(
    tree: StateTree,
    root: StateTransform,
    state: S,
    f: (node: StateTransform, tree: StateTree, state: S) => boolean | undefined | void,
  ): S {
    const ctx: VisitorCtx = { tree, state, f };
    _doPostOrder(ctx, root);
    return ctx.state;
  }

  function _preOrderFunc(this: VisitorCtx, c: Ref | undefined) {
    _doPreOrder(this, this.tree.transforms.get(c!)!);
  }
  function _doPreOrder(ctx: VisitorCtx, root: StateTransform) {
    const ret = ctx.f(root, ctx.tree, ctx.state);
    if (typeof ret === 'boolean' && !ret) return;
    const children = ctx.tree.children.get(root.ref);
    if (children && children.size) {
      children.forEach(_preOrderFunc, ctx);
    }
  }

  /**
   * Visit all nodes in a subtree in "pre order", meaning leafs get visited last.
   * If the visitor function returns false, the visiting for that branch is interrupted.
   */
  export function doPreOrder<S>(
    tree: StateTree,
    root: StateTransform,
    state: S,
    f: (node: StateTransform, tree: StateTree, state: S) => boolean | undefined | void,
  ): S {
    const ctx: VisitorCtx = { tree, state, f };
    _doPreOrder(ctx, root);
    return ctx.state;
  }

  function _subtree(n: StateTransform, _: any, subtree: StateTransform[]) {
    subtree.push(n);
  }
  /**
   * Get all nodes in a subtree, leafs come first.
   */
  export function subtreePostOrder(tree: StateTree, root: StateTransform) {
    return doPostOrder<StateTransform[]>(tree, root, [], _subtree);
  }

  function _visitNodeToJson(node: StateTransform, tree: StateTree, ctx: StateTransform.Serialized[]) {
    // const children: Ref[] = [];
    // tree.children.get(node.ref).forEach(_visitChildToJson as any, children);
    ctx.push(StateTransform.toJSON(node));
  }

  export interface Serialized {
    /** Transforms serialized in pre-order */
    transforms: StateTransform.Serialized[];
  }

  export function toJSON(tree: StateTree): Serialized {
    const transforms: StateTransform.Serialized[] = [];
    doPreOrder(tree, tree.root, transforms, _visitNodeToJson);
    return { transforms };
  }

  export function fromJSON(data: Serialized): StateTree {
    const nodes = HashMap.empty<Ref, StateTransform>().asMutable();
    const childSets = new Map<Ref, MutableChildSet>();
    const dependencySets = new Map<Ref, MutableChildSet>();

    for (const t of data.transforms) {
      const transform = StateTransform.fromJSON(t);
      nodes.set(transform.ref, transform);

      if (!childSets.has(transform.ref)) childSets.set(transform.ref, EmptyChildSet.asMutable());
      if (transform.ref !== transform.parent) childSets.get(transform.parent)!.add(transform.ref);

      if (!t.dependsOn) continue;
      for (const d of t.dependsOn) {
        if (!dependencySets.has(d)) dependencySets.set(d, EmptyChildSet.asMutable());
        dependencySets.get(d)!.add(t.ref);
      }
    }

    return create(nodes.asImmutable() as Transforms, persistentSets(childSets), persistentSets(dependencySets));
  }

  function persistentSets(sets: Map<Ref, MutableChildSet>) {
    const ret = HashMap.empty<Ref, ChildSet>().asMutable();
    sets.forEach((set, ref) => ret.set(ref, set.asImmutable()));
    return ret.asImmutable() as Children;
  }

  export function dump(tree: StateTree) {
    console.log({
      tr: (tree.transforms as unknown as HashMap<Ref, StateTransform>).toArray().map(([ref]) => ref),
      ch: (tree.children as unknown as HashMap<Ref, ChildSet>).toArray().map(([ref]) => ref),
    });
  }

  function _subtreeHasRef(tree: StateTree, root: StateTransform.Ref, ref: StateTransform.Ref) {
    if (root === ref) return true;
    const children = tree.children.get(root);
    const it = children.values();
    while (true) {
      const next = it.next();
      if (next.done) return false;
      if (_subtreeHasRef(tree, next.value, ref)) return true;
    }
  }

  /** Check if the subtree with the given root has the provided ref */
  export function subtreeHasRef(tree: StateTree, root: StateTransform.Ref, ref: StateTransform.Ref): boolean {
    if (!tree.transforms.has(root) || !tree.transforms.has(ref)) return false;
    return _subtreeHasRef(tree, root, ref);
  }

  export function getDecoratorRoot(tree: StateTree, ref: StateTransform.Ref): StateTransform.Ref {
    const children = tree.children.get(ref);
    if (children.size !== 1) return ref;
    const child = tree.transforms.get(children.first()!);
    if (child?.transformer.definition.isDecorator) return getDecoratorRoot(tree, child.ref);
    return ref;
  }

  export function setParamHashVersion(tree: StateTree, refs: StateTransform.Ref[]) {
    for (const ref of refs) {
      const transform = tree.transforms.get(ref);
      if (transform) {
        StateTransform.setParamsHashVersion(transform);
      }
    }
  }

  /** Re-use parameters of transforms with the same ref, transformer, and version */
  export function reuseTransformParams(destination: StateTree.Serialized, source: StateTree.Serialized) {
    const srcMap = new Map<StateTransform.Ref, StateTransform.Serialized>(source.transforms.map((t) => [t.ref, t]));

    for (const dest of destination.transforms) {
      const src = srcMap.get(dest.ref);
      if (!src) continue;
      if (dest.transformer !== src.transformer || dest.version !== src.version) continue;
      dest.params = src.params;
    }
  }
}
