/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The picture as a MolViewSpec document (`_spec` §8): what was written last, with the focus a node of its own.

import type { MVSData } from '@molstar/mvs-builder';
import { locationName } from '@molstar/core/util/location-name';
import type { StructPlugin } from '@molstar/struct-plugin';
import { keysOf, mayHoldPassword, plainUrls, withoutPasswords } from '@molstar/struct-plugin/extension';
import type { FocusOptions, PartNode } from '../parts.js';
import type { OwnPart } from './own.js';
import type { Selector } from './places.js';
import { type DocNode, firstLine } from './write.js';

export interface MvsOfParts {
  readonly data: MVSData;
  /** What a document cannot say, a sentence each. */
  readonly lost: readonly string[];
}

export interface WrittenScene {
  readonly nodes: readonly DocNode[];
  /** The page's own parts, and the name of the structure each is of. */
  readonly own?: readonly (OwnPart & { readonly name: string })[];
  readonly spin?: Extract<PartNode, { kind: 'spin' }>;
  readonly tooltips?: Extract<PartNode, { kind: 'tooltips' }>;
  readonly focus?: {
    readonly name: string;
    readonly found: { readonly selector: Selector };
    readonly options: FocusOptions;
  };
}

const Written = new WeakMap<StructPlugin, WrittenScene>();

export function keepWritten(plugin: StructPlugin, scene: WrittenScene): void {
  Written.set(plugin, scene);
}

const isNodes = (v: unknown): v is readonly DocNode[] =>
  Array.isArray(v) && v.every((n) => typeof n === 'object' && n !== null && typeof n.kind === 'string');

export function documentOf(plugin: StructPlugin | undefined): MvsOfParts {
  const { nodes = [], own = [], focus, spin, tooltips } = (plugin && Written.get(plugin)) ?? {};
  const lost: string[] = [];
  const from = focus?.options.from;
  const focused: DocNode | undefined = focus && {
    kind: 'component',
    params: { selector: focus.found.selector },
    children: [{ kind: 'focus', ...(from ? { params: { direction: from.map((v) => (v ? -v : 0)) } } : {}) }],
  };
  if (focus && (focus.options.radius === 0 || focus.found.selector === 'all'))
    lost.push('How near the camera is: the document looks at the same place, from its own distance');
  else if (focus) lost.push('What a focus draws around its place, and its interactions: the document only looks there');
  if (tooltips) lost.push('What the page itself says in the tooltip, by a function: a document has texts at places');
  if (spin) lost.push('The spin: a document stands still');
  for (const n of nodes) {
    const url = n.kind === 'download' ? String(n.params?.url) : 'data:';
    if (!/^[a-z][a-z0-9+.-]*:/i.test(url))
      lost.push(`The file '${url}' itself: the document reads it beside itself, so keep the two together`);
  }
  const more = new Map<string, DocNode[]>();
  for (const { name, of, value, structure } of own) {
    try {
      const said = of.toMVS?.(value as never, structure) as unknown;
      if (!of.toMVS) lost.push(`${of.name}(…): a part of the page's own, which has no toMVS`);
      else if (!isNodes(said))
        lost.push(`${of.name}(…): its toMVS gave no nodes, a list of { kind, params, children }`);
      else more.set(name, [...(more.get(name) ?? []), ...said]);
    } catch (e) {
      lost.push(`${of.name}(…): its toMVS failed: ${firstLine(e)}`);
    }
  }
  if (focused) more.set(focus!.name, [...(more.get(focus!.name) ?? []), focused]);
  const visit = (n: DocNode): DocNode => {
    if (!n.children) return n;
    const children = n.children.map(visit);
    return { ...n, children: [...children, ...((n.ref && more.get(n.ref)) || [])] };
  };
  // a document is a file given on, as a session's is (plugin › Security › Redaction)
  const said: DocNode = { kind: 'root', children: nodes.map(visit) };
  const root = withoutPasswords(said as never);
  const urls = plainUrls(root);
  for (const [i, url] of plainUrls(said as never).entries()) {
    const file = locationName(url);
    if (url !== urls[i]) lost.push(`The password in the address of '${file}': left out, so it is asked for without it`);
    const keys = keysOf(url).map((k) => `'${k}'`);
    if (keys.length)
      lost.push(
        `The access key (${keys.join(', ')}) in the address of '${file}' is kept: whoever has the document has it`,
      );
    if (mayHoldPassword(url)) lost.push(`The address of '${file}' may hold a password: it is kept as it is`);
  }
  const data = {
    kind: 'single',
    root,
    metadata: { version: '1', timestamp: new Date().toISOString() },
  };
  return { data: structuredClone(data) as unknown as MVSData, lost };
}
