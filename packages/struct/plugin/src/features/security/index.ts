/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The security part of the always-on composition: the read policy over the host's defaults, the policy-checking
// manager over the `assets` port, and the unknown-hosts prompt's model (`plugin.models.hostsPrompt`). An open of a
// file asks once for its hosts before anything changes (`fileScope`), then reads in the scope it returns.

import type { AssetManager } from '@molstar/core/util/assets';
import { policyAssetManager, type PolicyAssetManager } from '../../security/assets.js';
import type { SecurityBounds } from '../../security/bounds.js';
import type { SecurityRefusal } from '../../security/codes.js';
import { HostsPromptModel, unconfirmedHosts } from '../../security/hosts-prompt.js';
import type { LinkCommands } from '../../security/links.js';
import { type HostSecurityDefaults, type ReadContext, type ReadScope, readPolicy } from '../../security/policy.js';
import { redactLocation } from '../../security/text.js';

/** `config.security`, as the plugin reads it: the host's defaults chosen, the bounds, the link list. */
export interface SecurityConfig {
  readonly defaults: HostSecurityDefaults;
  readonly context?: ReadContext;
  readonly bounds: SecurityBounds;
  readonly linkCommands: LinkCommands;
}

export interface SecurityPart {
  readonly config: SecurityConfig;
  /** The `assets` port's manager, wrapped: every engine read judged by the runner's scope. */
  readonly assets: PolicyAssetManager;
  readonly hostsPrompt: HostsPromptModel;
  /** The `blob:` locations the plugin made (a dropped file): the only ones read. */
  readonly blobs: Set<string>;
  /**
   * The scope an open of a file reads in: its unknown hosts asked once (`unknownHosts: 'ask'`), before anything
   * changes; cancelled, nothing opens (`host-unconfirmed`).
   */
  fileScope(
    locations: readonly { location: string; what: string }[],
    options?: { file?: string; signal?: AbortSignal },
  ): Promise<ReadScope | { cancelled: true }>;
  dispose(): void;
}

/** The security part over the `assets` port's manager; `scope` is the runner's (the command run's origin). */
export function createSecurity(options: {
  config: SecurityConfig;
  manager: AssetManager;
  scope?: () => ReadScope | undefined;
  onRefused?: (refusal: SecurityRefusal) => void;
}): SecurityPart {
  const blobs = new Set<string>();
  const policy = readPolicy(options.config.defaults, options.config.context, blobs);
  const hostsPrompt = new HostsPromptModel();
  const assets = policyAssetManager(options.manager, policy, {
    ...(options.scope ? { scope: options.scope } : {}),
    ...(options.onRefused ? { onRefused: options.onRefused } : {}),
  });
  return {
    config: options.config,
    assets,
    hostsPrompt,
    blobs,
    async fileScope(locations, o = {}) {
      const hosts = unconfirmedHosts(locations, (l, s) => policy.judge(l, s));
      const answer = await hostsPrompt.ask(hosts, {
        ...(o.file !== undefined ? { file: redactLocation(o.file) } : {}),
        ...(o.signal ? { signal: o.signal } : {}),
      });
      return 'cancelled' in answer ? answer : { origin: 'file', allowedHosts: answer.allowed };
    },
    dispose() {
      hostsPrompt.dispose();
    },
  };
}
