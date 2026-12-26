/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The security feature (plugin › Security): the read policy over the host's defaults (`config.security`), the
// policy-checking manager over the `assets` port (its read seam, made before the engine), the link guard on every
// run, and the unknown-hosts prompt's model (`plugin.models.hostsPrompt`). An open of a file asks once for its hosts
// before anything changes (`fileScope`), then reads in the scope it returns.

import type { StateObjectCell } from '@molstar/core/state';
import type { AssetManager } from '@molstar/core/util/assets';
import type { CommandRefusal } from '@molstar/ui/commands/types';
import type { RunScope, StructCommand, StructRunOptions } from '../../commands/types.js';
import type { StructPluginConfig } from '../../config.js';
import { codeMessage } from '../../reporting/codes.js';
import { codedError } from '../../reporting/errors.js';
import type { StructIssue } from '../../reporting/log.js';
import { type PolicyAssetManager, policyAssetManager } from '../../security/assets.js';
import { routeEngineFetch } from '../../security/engine-fetch.js';
import { readOriginOf, type SecurityRefusal } from '../../security/codes.js';
import { type SecurityConfig, securityInForce } from '../../security/config.js';
import { AddressNames } from '../../security/address-names.js';
import { ReadGrants } from '../../security/grants.js';
import { KeptFiles } from '../../security/kept-files.js';
import { backgroundOf, CanvasOwner } from '../../security/canvas-owner.js';
import { HostsPromptModel, unconfirmedHosts } from '../../security/hosts-prompt.js';
import { checkRunOrigin, type LinkCommands } from '../../security/links.js';
import { type AssetPolicy, type ReadScope, readPolicy, unaskedWhy } from '../../security/policy.js';
import { locationName } from '@molstar/core/util/location-name';
import { redactLocation } from '../../security/text.js';
import type { StructFeature } from '../../spec.js';

declare module '../../commands/types.js' {
  interface StructModels {
    /** The unknown-hosts prompt: a pending request a host answers (plugin › Security › Files). */
    readonly hostsPrompt: HostsPromptModel;
    /** The read policy's answer without reading (plugin › Security › Policy, `check`): a view disables an action. */
    readonly readPolicy?: AssetPolicy;
  }
}

/** A run's scope as the policy judges it: its origin as a read origin, the hosts the person allowed for its open. */
export function readScopeOf(scope: RunScope | undefined): ReadScope | undefined {
  if (!scope) return undefined;
  const hosts = scope.allowedHosts;
  return {
    origin: readOriginOf(scope.origin),
    ...(hosts instanceof Set ? { allowedHosts: hosts as ReadonlySet<string> } : {}),
  };
}

/** A refused read as an issue on its source (the location redacted in the message, whole in nothing shown). */
export function refusalIssue(r: SecurityRefusal): StructIssue {
  return {
    code: r.code,
    severity: 'warning',
    message: r.message,
    ...(r.detail ? { source: redactLocation(r.detail) } : {}),
  };
}

/** What a read made now is for and ends with, once the engine and the runner are there (`init`). */
export interface SecurityReads {
  signals(bound: boolean): readonly AbortSignal[];
  /** The cell evaluated now. */
  reader(): StateObjectCell | undefined;
}

export interface SecurityPart {
  readonly hostsPrompt: HostsPromptModel;
  /** The `blob:` locations the plugin made (a dropped file): the only ones read. */
  readonly blobs: Set<string>;
  /** The `arcp:` archives the plugin opened (an `.mvsx`): their entries read as the file's, no other `arcp:`. */
  readonly archives: Set<string>;
  /** The policy-checking manager once the engine's manager was wrapped. */
  readonly assets: PolicyAssetManager | undefined;
  /** What the addresses are called (plugin › Loading, An address in words). */
  readonly names: AddressNames;
  /** What cells were let read, for a restore outside any run. */
  readonly grants: ReadGrants;
  /** The files a checkpoint keeps, and what a restore reads them from (plugin › History, Files of a step). */
  readonly files: KeptFiles;
  /** Whose the images of the canvas are. */
  readonly canvas: CanvasOwner;
  /** Whether all that made `cell` may be read as `scope` too. */
  mayRead(cell: StateObjectCell, scope: RunScope): boolean;
  /** Who reads and what ends it: set once by the feature's `init`. */
  reads: SecurityReads | undefined;
  /** Wraps the manager every read goes through. */
  wrap(manager: AssetManager): PolicyAssetManager;
  /**
   * The scope an open of a file reads in: its unknown hosts asked once (`unknownHosts: 'ask'`), before anything
   * changes; answered no, or with nobody to ask, it throws (`host-unconfirmed`) and nothing opens.
   */
  fileScope(
    locations: readonly { location: string; what: string }[],
    options?: { file?: string; signal?: AbortSignal },
  ): Promise<RunScope>;
  dispose(): void;
}

/** The security part of one plugin: `scope` is the runner's (the run's origin), `report` the log. */
export function createSecurity(options: {
  config: SecurityConfig['security'];
  scope?: () => RunScope | undefined;
  report?: (issue: StructIssue) => void;
}): SecurityPart {
  const blobs = new Set<string>();
  const archives = new Set<string>();
  const { defaults, context } = securityInForce(options.config);
  const policy = readPolicy(defaults, context, blobs, archives);
  const hostsPrompt = new HostsPromptModel();
  const grants = new ReadGrants();
  const scope = () => readScopeOf(options.scope?.());
  const canvas = new CanvasOwner(scope);
  let assets: PolicyAssetManager | undefined;
  const names = new AddressNames();
  const files = new KeptFiles(() => assets, grants, names);
  const part: SecurityPart = {
    hostsPrompt,
    names,
    grants,
    files,
    canvas,
    mayRead: ({ transform }, s) =>
      !transform.params || grants.readBy(transform.params).every((url) => policy.judge(url, readScopeOf(s)!).allowed),
    reads: undefined,
    blobs,
    archives,
    get assets() {
      return assets;
    },
    wrap(manager) {
      assets = policyAssetManager(manager, policy, {
        scope,
        canvas,
        signals: (bound) => part.reads?.signals(bound) ?? [],
        grants: { of: grants, reader: () => part.reads?.reader() },
        again: (asset, key) => files.again(asset, key),
        ...(options.report ? { onRefused: (r: SecurityRefusal) => options.report!(refusalIssue(r)) } : {}),
      });
      return assets;
    },
    async fileScope(locations, o = {}) {
      const hosts = unconfirmedHosts(locations, (l, s) => policy.judge(l, s));
      const answer = await hostsPrompt.ask(hosts, {
        ...(o.file !== undefined ? { file: redactLocation(o.file) } : {}),
        ...(o.signal ? { signal: o.signal } : {}),
      });
      if ('allowed' in answer) return { origin: 'file', allowedHosts: answer.allowed };
      const names = hosts.map((h) => h.host);
      const message = answer.unasked ? unaskedWhy(names, context) : 'Nothing opened: its hosts were not allowed';
      throw codedError('struct.security.host-unconfirmed', message);
    },
    dispose() {
      hostsPrompt.dispose();
    },
  };
  return part;
}

/**
 * The guard every run passes (plugin › Commands › Links): a `link` run runs only a safe command. It judges the run's
 * own origin: a nested run inherits it from the run it is part of (a group's bound `run`, a run given the lane run's
 * signal), never from whatever holds the lane.
 */
export function linkGuard(
  linkCommands: () => LinkCommands,
): (command: StructCommand, options: StructRunOptions) => CommandRefusal | undefined {
  return (command, options) => {
    const j = checkRunOrigin(command, options.scope?.origin ?? options.origin, linkCommands());
    return j.allowed ? undefined : { message: j.reason, code: j.code };
  };
}

/** Each plugin's part, by its composed config (one object per plugin): made by `assets`, read by `models`. */
const Parts = new WeakMap<StructPluginConfig, SecurityPart>();

/** The security part of the plugin whose config this is (made when its read seam was). */
export function securityPartOf(config: StructPluginConfig): SecurityPart | undefined {
  return Parts.get(config);
}

/** What an address is called in this plugin: `locationName`, numbered where another has the same. */
export const addressName = (config: StructPluginConfig, address: string): string =>
  securityPartOf(config)?.names.of(address) ?? locationName(address);

export const Security: StructFeature = {
  id: 'security',
  title: 'Security',
  readPolicy: true,
  assets(ctx) {
    const part = createSecurity({ config: ctx.config.security, scope: () => ctx.runs.scope(), report: ctx.report });
    Parts.set(ctx.config, part);
    return (manager) => part.wrap(manager);
  },
  models(ctx) {
    // never a part that reads unjudged: the policy is made with the engine's read seam, or not at all
    const part = Parts.get(ctx.config);
    if (!part?.assets) {
      const code = 'struct.compose.policy-not-built-in';
      throw codedError(code, codeMessage(code, { id: 'security' }), undefined, undefined, { id: 'security' });
    }
    const assets = part.assets;
    return { hostsPrompt: part.hostsPrompt, readPolicy: { check: (l, o) => assets.check(l, o) } satisfies AssetPolicy };
  },
  init(ctx) {
    const part = Parts.get(ctx.config)!;
    const offGuard = ctx.runs.guard(linkGuard(() => ctx.config.security.linkCommands));
    // each run reads through the policy as its own scope: a view run beside a lane is judged as itself
    const assets = part.assets!;
    const offAssets = ctx.runs.scopeAssets((scope) => assets.forScope(readScopeOf(scope)!));
    const offFiles = ctx.runs.keepFiles(part.files);
    // the engine's reads: whose cell, and what ends them (plugin › Security › Reads again)
    const { data } = ctx.engine.state;
    part.reads = { signals: (bound) => ctx.runs.signals(bound), reader: () => data.evaluating };
    const evaluated = data.events.cell.stateUpdated.subscribe((e) => part.grants.evaluated(e.cell));
    // a step's canvas, a transition's frame, whoever has it written and when (plugin › Security › The canvas's images)
    const written = ctx.engine.state.snapshotCanvas.subscribe((canvas) => {
      const background = backgroundOf(canvas);
      if (background) part.canvas.show(background);
    });
    // the engine's own `fetch` through the same manager: judged as any read (plugin › Security › Policy)
    const unroute = routeEngineFetch(ctx.engine);
    return () => {
      evaluated.unsubscribe();
      written.unsubscribe();
      unroute();
      offGuard();
      offAssets();
      offFiles();
      part.dispose();
      Parts.delete(ctx.config);
    };
  },
};
