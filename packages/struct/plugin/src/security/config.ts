/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `config.security` (plugin › Configuration; plugin › Security › Defaults): which host's defaults apply, each host's
// policy per origin, where relative and `file:` locations resolve, the `data:` bound, the bounds and the link list.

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
    /** Relative locations resolve against it (the page); none: relative locations are refused. */
    base?: string;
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
      ...(config.base !== undefined ? { base: config.base } : {}),
      ...(config.root !== undefined ? { root: config.root } : {}),
      dataUrlMaxBytes: config.dataUrlMaxBytes,
      policyPath: `config.security.${config.host}`,
    },
  };
}
