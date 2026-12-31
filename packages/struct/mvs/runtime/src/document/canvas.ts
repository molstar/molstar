/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { deepClone, deepEqual } from '@molstar/core/util/object';
import type { PluginContext } from '@molstar/engine/context';
import type { Canvas3DProps } from '@molstar/graphics/canvas3d/canvas3d';
import { canonicalJsonString } from '@molstar/mvs-builder/json';
import { modifyCanvasProps } from '../camera.js';
import type { MolstarNode } from '../tree/molstar/molstar-tree.js';
import { OwnCanvasRecords } from './record.js';

// What documents say of the canvas (`load.md §7`, The canvas): one record for all of them. Per item the value before any
// document, and who says what, the last one shown.

const Effects = ['outline', 'shadow', 'occlusion', 'dof', 'bloom'] as const;
type Effect = (typeof Effects)[number];
type CanvasItem = 'color' | 'fog' | 'background' | Effect;
const Items: readonly CanvasItem[] = ['color', 'fog', 'background', ...Effects];
/** An effect's keys in the node's `molstar_postprocessing`: its switch and its values. */
const EffectKeys: Record<Effect | 'fog', readonly [string, string]> = {
  outline: ['enable_outline', 'outline_params'],
  shadow: ['enable_shadow', 'shadow_params'],
  occlusion: ['enable_ssao', 'ssao_params'],
  dof: ['enable_depth_of_field', 'depth_of_field_params'],
  bloom: ['enable_bloom', 'bloom_params'],
  fog: ['enable_fog', 'fog_params'],
};

type CanvasNode = Pick<MolstarNode<'canvas'>, 'params' | 'custom'>;
interface Said {
  readonly document: string;
  /** What the node says of the item. */
  readonly said: string;
  /** As the canvas took it, in a list of one; none: not written yet (no canvas). */
  readonly wrote?: readonly [unknown];
}
export interface CanvasSaid {
  readonly nodes: Readonly<Record<string, CanvasNode>>;
  readonly items: Partial<Record<CanvasItem, { readonly before?: readonly [unknown]; readonly said: readonly Said[] }>>;
}

/**
 * Whose the images the canvas reads are (`load.md §7`, The canvas): an app's, for a reader of its own. What it gives is
 * kept with a value and handed back as that value is written again.
 */
export interface CanvasOwners {
  /** Who names what is written now. */
  readonly writer: unknown;
  /** Who named the image the canvas shows. */
  readonly shown: unknown;
  /** `write`, the images of the `background` it writes (`postprocessing.background`) read as `owner`. */
  as<T>(owner: never, write: () => T, background: unknown): T;
}
/** By a node, and by a value of before any: what a file brought has none. */
const OwnerOf = new WeakMap<object, unknown>();

const readItem = (p: Canvas3DProps, item: CanvasItem): unknown =>
  item === 'color'
    ? p.renderer.backgroundColor
    : item === 'fog'
      ? p.cameraFog
      : (p.postprocessing as unknown as Record<string, unknown>)[item];

function writeItems(
  plugin: PluginContext,
  values: ReadonlyMap<CanvasItem, unknown>,
  owners: CanvasOwners | undefined,
  owner: unknown,
) {
  if (!values.size) return;
  const postprocessing: Record<string, unknown> = {};
  for (const item of [...Effects, 'background'] as const) if (values.has(item)) postprocessing[item] = values.get(item);
  const props = {
    ...(values.has('color') ? { renderer: { backgroundColor: values.get('color') } } : {}),
    ...(values.has('fog') ? { cameraFog: values.get('fog') } : {}),
    ...(Object.keys(postprocessing).length ? { postprocessing } : {}),
  } as Parameters<PluginContext['setCanvas3DProps']>[0];
  const write = () => plugin.setCanvas3DProps(props);
  if (owners && values.has('background')) owners.as(owner as never, write, values.get('background'));
  else write();
}

/** What the node says of `item`; undefined: it does not name it. */
function saidOf(node: CanvasNode | undefined, item: CanvasItem): string | undefined {
  if (!node) return undefined;
  if (item === 'color') return canonicalJsonString((node.params?.background_color ?? null) as never);
  const custom = (node.custom?.molstar_postprocessing ?? {}) as Record<string, unknown>;
  if (item === 'background') return custom.background ? canonicalJsonString(custom.background as never) : undefined;
  const [on, values] = EffectKeys[item];
  return typeof custom[on] === 'boolean'
    ? canonicalJsonString([custom[on], custom[values] ?? null] as never)
    : undefined;
}

export interface CanvasUpdate {
  /** The record after it; undefined: no document names anything. */
  readonly said: CanvasSaid | undefined;
  readonly changed: boolean;
}

/**
 * Writes what `document`'s `node` says differently from `old`, and what no document could write yet. An item nobody
 * names any more, or whose last writer leaves, gets the value before, or the other document's, unless somebody changed
 * it since. `document` undefined: only what is due. Nothing is taken from an `old` that a file brought. `behind`: the
 * background an app keeps under the one it shows, which is what comes back.
 */
export function updateCanvas(
  plugin: PluginContext,
  last: CanvasSaid | undefined,
  document?: string,
  node?: CanvasNode,
  owners?: CanvasOwners,
  behind?: () => number | undefined,
): CanvasUpdate {
  const old = last && OwnCanvasRecords.has(last) ? last : undefined;
  const nodes = { ...old?.nodes };
  if (document !== undefined) {
    if (node) {
      nodes[document] = { params: node.params, ...(node.custom ? { custom: node.custom } : {}) } as CanvasNode;
      OwnerOf.set(nodes[document], owners?.writer);
    } else delete nodes[document];
  }
  const now = plugin.canvas3d?.props;
  const items: { -readonly [K in CanvasItem]?: { before?: readonly [unknown]; said: Said[] } } = {};
  const values = new Map<CanvasItem, unknown>();
  const written: CanvasItem[] = [];
  let owner: unknown;
  for (const item of Items) {
    const was = old?.items[item];
    let said = [...(was?.said ?? [])];
    if (document !== undefined) {
      const says = saidOf(node, item);
      const own = said.find((s) => s.document === document);
      if (own?.said !== says) {
        said = said.filter((s) => s !== own);
        if (says !== undefined) said.push({ document, said: says });
      }
    }
    const shown = said.at(-1);
    const wasShown = was?.said.at(-1);
    let before = was?.before;
    if (now && (shown !== wasShown || (shown && !shown.wrote))) {
      const current = readItem(now, item);
      const theirs = !!wasShown?.wrote && !deepEqual(current, wasShown.wrote[0]);
      if (shown && (!shown.wrote || !theirs)) {
        // (changed by somebody since: that is what comes back later)
        if (!before || theirs) {
          before = [(item === 'color' ? behind?.() : undefined) ?? deepClone(current)];
          if (item === 'background') OwnerOf.set(before, owners?.shown);
        }
        if (item === 'background') owner = OwnerOf.get(nodes[shown.document]);
        values.set(
          item,
          shown.wrote
            ? shown.wrote[0]
            : readItem(modifyCanvasProps(now, nodes[shown.document] as never, undefined), item),
        );
        written.push(item);
      } else if (!shown && before && !theirs) {
        if (item === 'background') owner = OwnerOf.get(before);
        values.set(item, before[0]);
      }
    }
    if (said.length) items[item] = { ...(before ? { before } : {}), said };
  }
  for (const [item, value] of [...values]) if (deepEqual(readItem(now!, item), value)) values.delete(item);
  writeItems(plugin, values, owners, owner);
  // (as the canvas keeps it: filled with defaults, limited to what the device draws)
  for (const item of written) {
    const { said } = items[item]!;
    said[said.length - 1] = { ...said.at(-1)!, wrote: [deepClone(readItem(plugin.canvas3d!.props, item))] };
  }
  const said = Object.keys(items).length ? { nodes, items } : undefined;
  if (said) OwnCanvasRecords.add(said);
  return {
    said,
    changed: values.size > 0,
  };
}
