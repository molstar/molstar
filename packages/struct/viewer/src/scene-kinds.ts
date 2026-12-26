/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The kinds a part or a piece may be for (viewer › Composition, Refused by name): a node's, and a Scene row's. An
// extension's own node kind (`ext:<name>`) is any.

import type { SceneNode } from '@molstar/struct-plugin';
import type { SceneGroup, SceneSection } from './views/scene/scene-row.js';

export type SceneNodeKind = SceneNode['kind'];
/** What kind of row of Scene: a node's kind, or that of a row that is no node. */
export type SceneRowKind =
  | SceneNodeKind
  | `group:${SceneGroup}`
  | `section:${SceneSection}`
  | 'place'
  | 'focus'
  | 'focus:recent';

type Listed<K extends string> = Readonly<Record<Exclude<K, `ext:${string}`>, 1>>;

const NodeKinds: Listed<SceneNodeKind> = {
  structure: 1,
  component: 1,
  representation: 1,
  volume: 1,
  'volume-representation': 1,
  density: 1,
  'density-channel': 1,
  shape: 1,
  particles: 1,
  'particles-representation': 1,
  'particles-cell': 1,
  measurement: 1,
  sequence: 1,
  looks: 1,
  entity: 1,
  chain: 1,
  residue: 1,
};
const RowKinds: Listed<SceneRowKind> = {
  ...NodeKinds,
  'group:trajectory': 1,
  'group:entities': 1,
  'group:sequence': 1,
  'group:components': 1,
  'group:other': 1,
  'group:frames': 1,
  'section:volumes': 1,
  'section:particles': 1,
  'section:shapes': 1,
  'section:measurements': 1,
  'section:focus': 1,
  place: 1,
  focus: 1,
  'focus:recent': 1,
};

/** The first of `kinds` that is none, and what there is; undefined: all are. */
export function unknownKind(
  kinds: readonly string[],
  of: 'node' | 'row',
): { readonly kind: string; readonly known: readonly string[] } | undefined {
  const known = of === 'node' ? NodeKinds : RowKinds;
  const kind = kinds.find((k) => !k.startsWith('ext:') && !Object.hasOwn(known, k));
  return kind === undefined ? undefined : { kind, known: Object.keys(known) };
}
