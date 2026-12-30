/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `config.security` (plugin › Configuration; plugin › Security › Defaults): which host's defaults apply, each host's
// policy per origin, where relative and `file:` locations resolve, the `data:` bound, the bounds and the link list.

import { PackedBase, pagePackedFiles } from '../packed-files.js';
import { DefaultSecurityBounds, type SecurityBounds } from './default-bounds.js';
import type { LinkCommands } from './links.js';
import {
  appSecurityDefaults,
  embeddedSecurityDefaults,
  type HostSecurityDefaults,
  nodeSecurityDefaults,
  type ReadContext,
  testSecurityDefaults,
} from './policy.js';

/** The hosts whose defaults the security spec names. */
export type SecurityHost = 'app' | 'embedded' | 'node' | 'test';

export interface SecurityConfig {
  security: {
    /**
     * Whose defaults apply: `embedded` in a page, `node` outside a browser (no `document`: a server fetching what a
     * file names is request forgery); the app says `app`.
     */
    host: SecurityHost;
    app: HostSecurityDefaults;
    embedded: HostSecurityDefaults;
    node: HostSecurityDefaults;
    test: HostSecurityDefaults;
    /**
     * Relative locations resolve against it, under its folder only; none: the page they are read from (the app's and an
     * embedding's), outside a page refused.
     */
    base?: string;
    /**
     * More folders whose files are the page's own, each by an absolute address in it (a scene file's, whose neighbours
     * it names): read as those of the page's folder, on a private host and over `http:` too.
     */
    folders?: readonly string[];
    /** `file:` locations are read under it only (Node). */
    root?: string;
    /** 16 MB. */
    dataUrlMaxBytes: number;
    /** The bounds table (plugin › Security › Bounds). */
    bounds: SecurityBounds;
    /** `'safe'`: the commands flagged safe; a list only narrows them. */
    linkCommands: LinkCommands;
  };
}

/** A page: a `document` (Node, a worker and a server have none). */
export const inBrowser = () => typeof document !== 'undefined';

/**
 * The page's own address: `<base>`'s where it is on the page's origin, else the page's. None for a page of no server (a
 * `file:`, a sandboxed frame), but for one that has its files with it: a folder that stands for its own (`packed-files.ts`).
 */
export function pageLocation(): string | undefined {
  if (!inBrowser()) return undefined;
  for (const at of [document.baseURI, document.location?.href]) {
    try {
      const url = new URL(at);
      if (/^https?:$/.test(url.protocol) && url.origin === globalThis.origin) return url.href;
    } catch {
      // not a location
    }
  }
  return pagePackedFiles() ? PackedBase : undefined;
}

export function SecurityConfigDefaults(): SecurityConfig {
  return {
    security: {
      host: inBrowser() ? 'embedded' : 'node',
      app: appSecurityDefaults(),
      embedded: embeddedSecurityDefaults(),
      node: nodeSecurityDefaults(),
      test: testSecurityDefaults(),
      dataUrlMaxBytes: 16 * 1024 * 1024,
      bounds: { ...DefaultSecurityBounds },
      linkCommands: 'safe',
    },
  };
}

/** The defaults in force and where locations resolve, from `config.security`. */
export function securityInForce(config: SecurityConfig['security']): {
  defaults: HostSecurityDefaults;
  context: ReadContext;
} {
  return {
    defaults: config[config.host],
    context: {
      ...(config.base !== undefined
        ? { base: config.base }
        : config.host === 'app' || config.host === 'embedded'
          ? { page: pageLocation }
          : {}),
      ...(config.folders?.length ? { folders: config.folders } : {}),
      ...(config.root !== undefined ? { root: config.root } : {}),
      dataUrlMaxBytes: config.dataUrlMaxBytes,
      policyPath: `config.security.${config.host}`,
    },
  };
}
