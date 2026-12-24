/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { refsAsText } from '@molstar/seq-core/lang';
import { parseAddress, printAddress, type Value } from '@molstar/core/repr/tree';
import { operandFits } from '@molstar/seq-core/theme/ids';
import type { Overlay, OverlayNode, StaticModel } from '@molstar/seq-core/resolve';
import { type ResolvedLayer, type ResolvedSection, type ResolvedTrack, type ResolvedView } from './view.js';

// Track templates (_spec/resolve.md "Resolved view", Templates): the resolved view holds a template, never its expansion;
// at layout a template is expanded over the overlay into a track per matching node, in order. An instance's layers
// without data draw its node (its annotation on its target), carried to the section along the overlay's path. One
// expansion per template per overlay: an arrival changes the overlay, and the next layout expands again.

const expansions = new WeakMap<Overlay, Map<string, readonly ResolvedTrack[]>>();

/** The depth of nested sources the view's templates need, by their source: what the overlay opens (EC-179). */
export function templateNeeds(view: ResolvedView): Map<string, number> {
  const out = new Map<string, number>();
  for (const s of view.sections)
    for (const t of s.tracks)
      if (t.template) out.set(t.template.source, Math.max(out.get(t.template.source) ?? 0, t.template.depth));
  return out;
}

function atom(written: Value | undefined): string | number | bigint | undefined {
  // a ref (an address atom once normalized) compares by its text
  const v = refsAsText(written);
  return typeof v === 'string' || typeof v === 'number' || typeof v === 'bigint'
    ? v
    : typeof v === 'boolean'
      ? String(v)
      : undefined;
}

/** A param as a filter compares it: always text, so a value matches as written. */
function atomText(written: Value | undefined): string | undefined {
  const v = atom(written);
  return v === undefined ? undefined : String(v);
}

function compare(a: string | number | bigint | undefined, b: string | number | bigint | undefined): number {
  if (a === b) return 0;
  if (a === undefined) return 1;
  if (b === undefined) return -1;
  // `<`, never a difference: a bigint minus a number throws
  if (typeof a !== 'string' && typeof b !== 'string') return a < b ? -1 : a > b ? 1 : 0;
  const x = String(a);
  const y = String(b);
  return x < y ? -1 : x > y ? 1 : 0;
}

/** The node's top ancestor's key (a nested node is named by the node of its spec source it came under). */
function rootKey(overlay: Overlay, n: OverlayNode): string {
  let at = n;
  for (let up = overlay.node(at.source); up; up = overlay.node(up.source)) at = up;
  return at.key;
}

/** The nodes a template selects: of its kind, at its depth under its source, filtered, in its order (then key). */
export function templateNodes(track: ResolvedTrack, overlay: Overlay): OverlayNode[] {
  const t = track.template;
  if (!t) return [];
  const by = t.order.startsWith('-') ? t.order.slice(1) : t.order;
  const sign = t.order.startsWith('-') ? -1 : 1;
  const value = (n: OverlayNode) => (by === 'key' ? n.key : atom(n.node.params?.[by]));
  const filter = Object.entries(t.filter).map(([k, v]) => [k, operandFits(v)] as const);
  return overlay.nodes
    .filter(
      (n) =>
        n.root === t.source &&
        n.depth === t.depth &&
        n.kind === t.kind &&
        filter.every(([k, fits]) => fits(atomText(n.node.params?.[k]))),
    )
    .sort((a, b) => sign * compare(value(a), value(b)) || compare(a.address, b.address));
}

/** A template layer on one node: its annotation on its target, carried to the section; not placed when it cannot be. */
function instanceLayer(
  model: StaticModel,
  overlay: Overlay,
  layer: ResolvedLayer,
  node: OverlayNode,
  track: string,
  section: string,
  via?: readonly string[],
): ResolvedLayer {
  const address = layer.address ? `${track}/${layer.address.slice(layer.address.lastIndexOf('/') + 1)}` : undefined;
  const { address: _, ...rest } = layer;
  const base = { ...rest, ...(address ? { address } : {}) };
  const a = overlay.annotation(node.address);
  if (!a || layer.shape !== a.shape) return { ...base, placed: false };
  const length = (model.systems.get(a.target) ?? overlay.system(a.target))?.length;
  const data = {
    kind: 'address' as const,
    address: node.address,
    system: a.target,
    shape: a.shape,
    access: a.access,
    ...(length !== undefined ? { length } : {}),
  };
  if (a.target === section) return { ...base, data, placed: true };
  const path = overlay.path(a.target, section, via).path;
  return path ? { ...base, data, path, placed: true } : { ...base, data, placed: false };
}

/**
 * A template track's instances over the overlay: a track per selected node (its address the template's, then
 * `(node :at <node>)`; its label the template's and its node's key), its layers without data on that node. Kept per
 * overlay, so a frame that keeps its overlay keeps its instances.
 */
export function expandTemplate(
  model: StaticModel,
  overlay: Overlay,
  section: ResolvedSection,
  track: ResolvedTrack,
  max = Number.POSITIVE_INFINITY,
): readonly ResolvedTrack[] {
  if (!track.template) return [];
  let byTrack = expansions.get(overlay);
  if (!byTrack) expansions.set(overlay, (byTrack = new Map()));
  const k = `${section.address}\u0000${track.address}\u0000${max}`;
  const hit = byTrack.get(k);
  if (hit) return hit;
  const segments = parseAddress(track.address).pattern?.segments ?? [];
  const out: ResolvedTrack[] = [];
  // at most `max` instances: the work is bounded before it starts
  for (const node of templateNodes(track, overlay).slice(0, max)) {
    const address = printAddress([...segments, { kind: 'node', params: { at: node.address } }]);
    const layers = track.layers.map((l) =>
      l.placed || l.data ? l : instanceLayer(model, overlay, l, node, address, section.axis.system, section.via),
    );
    const { template: _, ...rest } = track;
    out.push({ ...rest, address, label: `${track.label} ${rootKey(overlay, node)}`, layers });
  }
  byTrack.set(k, out);
  return out;
}
