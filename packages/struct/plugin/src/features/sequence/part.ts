/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A sequence part (plugin › Sequence › Parts): layer types and layouts of Seq*'s past the band's own (rings, pairs,
// grids, alignment rows, regions), or another package's Seq* extension. A composition names each as the part
// (`parts/<id>.ts`: its code in the start), as its lazy loader (`parts/lazy.ts`: fetched when a SeqViewSpec first asks
// for it), or not at all. No part's code is reached here.

import type { Node } from '@molstar/core/repr/tree';
import type { SeqExtension } from '@molstar/seq-viewer/headless';

/** The part itself: a Seq* extension, Seq*'s own (`RingsPart`) or another package's. */
export type SequencePart = SeqExtension;

/** A part's lazy loader. */
export interface LazySequencePart {
  /** The extension's id: a spec that names `<id>:…`, or lists the id in its `extensions`, asks for it. */
  readonly id: string;
  readonly title: string;
  /** The names a spec asks for it by besides: layer types, layouts, `bridge`. */
  readonly draws?: readonly string[];
  load(): Promise<SequencePart>;
}

export type AnySequencePart = SequencePart | LazySequencePart;

export const isLazySequencePart = (p: AnySequencePart): p is LazySequencePart => 'load' in p;

/** What a spec asks to be drawn with: its layers' types, its views' and sections' layouts, `bridge`, namespaced pictures. */
export function drawnWith(root: Node): { layers: Set<string>; layouts: Set<string>; other: Set<string> } {
  const layers = new Set<string>();
  const layouts = new Set<string>();
  const other = new Set<string>();
  const walk = (n: Node) => {
    const { type, layout, content } = (n.params ?? {}) as Record<string, unknown>;
    if (n.kind === 'layer' && typeof type === 'string') layers.add(type);
    if ((n.kind === 'view' || n.kind === 'section') && typeof layout === 'string') layouts.add(layout);
    if (n.kind === 'navigator' && typeof content === 'string' && content.includes(':')) other.add(content);
    if (n.kind === 'bridge') other.add('bridge');
    n.children?.forEach(walk);
  };
  walk(root);
  return { layers, layouts, other };
}

/** The lazy parts a spec asks for. */
export function partsOf(root: Node, parts: readonly LazySequencePart[]): LazySequencePart[] {
  if (!parts.length) return [];
  const { layers, layouts, other } = drawnWith(root);
  const names = [...layers, ...layouts, ...other];
  const listed = root.params?.extensions;
  const ids = listed && typeof listed === 'object' ? Object.keys(listed) : [];
  return parts.filter(
    (p) => ids.includes(p.id) || names.some((n) => n.startsWith(`${p.id}:`) || !!p.draws?.includes(n)),
  );
}
