/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// v5's properties nodes (plugin › Loading › Hierarchy): a model's and a structure's custom-properties decorators, made
// by every load. A property is set as a param update of its node, so its undo is one too. v5 registered every property
// at the start, so a node's params named them all; a lazy part registers its property later, and the engine's update
// leaves a property its node's params do not name as it is. So a checkpoint keeps, for each node, the props of every
// registered property its params do not name, and a restore names them in the node again where the property reads
// other props now: those props, or its defaults when it was registered after (it had never been set).

import { type StateTransform, StateTree } from '@molstar/core/state';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { PluginContext } from '@molstar/plugin/context';

/** The two decorators' transformer ids. */
export const ModelPropertiesId = 'ms-plugin.custom-model-properties';
export const StructurePropertiesId = 'ms-plugin.custom-structure-properties';

/** Whether a transform is one of v5's properties nodes. */
export function isPropertiesNode(t: StateTransform | undefined): boolean {
  const id = t?.transformer.id;
  return id === ModelPropertiesId || id === StructurePropertiesId;
}

/**
 * A model's or a structure's properties node: its decorator child, looked for through the decorators above it (a
 * conformation transform a move or a superposition inserted after it, taking the structure's children). None when the
 * tree has none (MVS, an older session).
 */
export function propertiesNodeOf(engine: PluginContext, ref: string): StateTransform | undefined {
  const tree = engine.state.data.tree;
  let at = ref;
  for (;;) {
    if (!tree.transforms.has(at)) return undefined;
    let next: string | undefined;
    for (const c of tree.children.get(at).values()) {
      const t = tree.transforms.get(c);
      if (isPropertiesNode(t)) return t;
      if (t.transformer.definition.isDecorator) next = c;
    }
    if (next === undefined) return undefined;
    at = next;
  }
}

type PropertiesParams = { readonly autoAttach: readonly string[]; readonly properties: Record<string, unknown> };
type Provider = { readonly defaultParams: PD.Params; props(data: unknown): unknown };
type Registry = { getParams(data?: unknown): { properties: { params: PD.Params } }; get(name: string): Provider };

/** Props by node ref and property name: what the properties nodes' params do not name. */
export type UnnamedProperties = ReadonlyMap<string, Readonly<Record<string, unknown>>>;

function registryOf(engine: PluginContext, t: StateTransform): Registry {
  return (t.transformer.id === ModelPropertiesId
    ? engine.customModelProperties
    : engine.customStructureProperties) as unknown as Registry;
}

/** The node's data as its properties read it: the model, or the structure's root. */
function dataOf(engine: PluginContext, t: StateTransform): unknown {
  const data = engine.state.data.cells.get(t.ref)?.obj?.data as { root?: unknown } | undefined;
  return t.transformer.id === StructurePropertiesId ? data?.root : data;
}

/** At a checkpoint: each properties node's registered properties its params do not name, with their props now. */
export function unnamedProperties(engine: PluginContext): UnnamedProperties {
  const out = new Map<string, Record<string, unknown>>();
  const tree = engine.state.data.tree;
  for (const t of StateTree.subtreePostOrder(tree, tree.root)) {
    if (!isPropertiesNode(t)) continue;
    const data = dataOf(engine, t);
    if (!data) continue;
    const named = (t.params as PropertiesParams | undefined)?.properties ?? {};
    const registry = registryOf(engine, t);
    let props: Record<string, unknown> | undefined;
    for (const name of Object.keys(registry.getParams(data).properties.params)) {
      if (name in named) continue;
      props ??= {};
      props[name] = registry.get(name).props(data);
    }
    if (props) out.set(t.ref, props);
  }
  return out;
}

/**
 * `tree`, its properties nodes naming every property the current tree's same node names and they do not: with the props
 * it had at the checkpoint (`unnamed`), else its defaults (registered since); `tree` itself when none.
 */
export function withRegisteredProperties(
  engine: PluginContext,
  tree: StateTree,
  unnamed: UnnamedProperties,
): StateTree {
  const current = engine.state.data.tree;
  let edited: ReturnType<StateTree['asTransient']> | undefined;
  for (const t of StateTree.subtreePostOrder(tree, tree.root)) {
    if (!isPropertiesNode(t)) continue;
    const now = current.transforms.has(t.ref) ? current.transforms.get(t.ref) : undefined;
    if (!now || now === t) continue;
    const nowProps = (now.params as PropertiesParams | undefined)?.properties ?? {};
    const was = t.params as PropertiesParams | undefined;
    const wasProps = was?.properties ?? {};
    const kept = unnamed.get(t.ref);
    const data = dataOf(engine, t);
    let properties: Record<string, unknown> | undefined;
    for (const name of Object.keys(nowProps)) {
      if (name in wasProps) continue;
      let provider: Provider;
      try {
        provider = registryOf(engine, t).get(name);
      } catch {
        continue; // not registered (its part gone): left as the checkpoint has it
      }
      const props = kept?.[name] ?? PD.getDefaultValues(provider.defaultParams);
      // what the property reads now already: the node left as the checkpoint has it
      if (data && PD.areEqual(provider.defaultParams, provider.props(data) as never, props as never)) continue;
      properties ??= { ...wasProps };
      properties[name] = props;
    }
    if (!properties) continue;
    edited ??= tree.asTransient();
    edited.setParams(t.ref, { autoAttach: [], ...was, properties });
  }
  return edited ? edited.asImmutable() : tree;
}
