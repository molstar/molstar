/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a session reads that is not in its file (`@molstar/struct-plugin/session-io`): for who puts the files beside it, a
// page made of it.

import { type Node, visitTree } from '@molstar/core/repr/tree';
import { soundsOf, textAddresses } from '@molstar/mvs-builder/addresses';
import { addressesOf } from './addresses.js';

export interface SessionReads {
  /** What its scene and its steps are made of. */
  readonly addresses: readonly string[];
  /** The pictures and the sounds that its story's texts name, and the sounds of its steps. */
  readonly told: readonly string[];
  /** Servers asked for a part at a time (a density stream's): no file, so nothing to put beside it. */
  readonly servers: readonly string[];
}

const isOnNetwork = (address: unknown): address is string =>
  typeof address === 'string' && /^https?:\/\//i.test(address);

export function sessionReads(root: Node): SessionReads {
  const addresses = new Set<string>();
  const servers = new Set<string>();
  for (const [address, key] of addressesOf(root))
    if (isOnNetwork(address)) (key === 'serverUrl' ? servers : addresses).add(address);
  const told = new Set<string>();
  visitTree(root, ({ kind, params }) => {
    if (kind !== 'step' || !params) return;
    const found: unknown[] = [];
    if (typeof params.description === 'string' && params['description-format'] !== 'plaintext')
      found.push(...textAddresses(params.description).map((f) => f.address));
    const onLoad = (params.engine as { onLoadMarkdownCommands?: object } | undefined)?.onLoadMarkdownCommands;
    if (onLoad && typeof onLoad === 'object') found.push(...soundsOf(new Map(Object.entries(onLoad))));
    for (const a of found) if (isOnNetwork(a) && !addresses.has(a)) told.add(a);
  });
  return { addresses: [...addresses], told: [...told], servers: [...servers] };
}
