/**
 * Copyright (c) 2023-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Adam Midlik <midlik@gmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { deepClone } from '@molstar/mvs-builder/object';
import { createMVSX } from '@molstar/mvs-builder/export';
import { MVSAnimationSchema } from '@molstar/mvs-builder/tree/animation/animation-tree';
import type { MVSAnimationTree } from '@molstar/mvs-builder/tree/animation/animation-tree';
import {
  findUris,
  replaceUris,
  resolveUri,
  treeToString,
  windowUrl,
} from '@molstar/mvs-builder/tree/generic/tree-utils';
import { treeValidationIssues } from '@molstar/mvs-builder/tree/generic/tree-validation';
import { Root, createMVSBuilder } from '@molstar/mvs-builder/tree/mvs/mvs-builder';
import { MVSTreeSchema } from '@molstar/mvs-builder/tree/mvs/mvs-tree';
import type { MVSTree } from '@molstar/mvs-builder/tree/mvs/mvs-tree';
import { molQLValidationIssues } from './molql-validation.js';
import type { ExpressionValidationOptions } from '@molstar/struct-query-language/language/validation';

export interface MVSValidationOptions {
  /** Treat extra node parameters as validation issues. */
  noExtra?: boolean;
  /** Resolve MolQL symbol definitions, including custom vocabulary. Defaults to the standard MolScript symbol table. */
  getMolQLSymbol?: ExpressionValidationOptions['getSymbol'];
}

/** Top-level metadata for a MVS file (single-state or multi-state). */
export interface GlobalMetadata {
  /** Name of this MVSData */
  title?: string;
  /** Detailed description of this view */
  description?: string;
  /** Format of `description`. Default is 'markdown'. */
  description_format?: 'markdown' | 'plaintext';
  /** Timestamp when this view was exported. */
  timestamp: string;
  /** Version of MolViewSpec used to write this file. */
  version: string;
}
export const GlobalMetadata = {
  create(metadata?: Pick<GlobalMetadata, 'title' | 'description' | 'description_format'>): GlobalMetadata {
    return {
      ...metadata,
      version: `${MVSData.SupportedVersion}`,
      timestamp: utcNowISO(),
    };
  },
};

/** Metadata for an individual snapshot. */
export interface SnapshotMetadata {
  /** Name of this snapshot. */
  title?: string;
  /** Detailed description of this snapshot. */
  description?: string;
  /** Format of `description`. Default is 'markdown'. */
  description_format?: 'markdown' | 'plaintext';
  /** Unique identifier of this state, useful when working with collections of states. */
  key?: string;
  /** Timespan for snapshot, in milliseconds. Does not include time of the camera transition. */
  duration_ms?: number;
  /** @deprecated Use `duration_ms` instead. */
  linger_duration_ms?: number;
  /**
   * @deprecated Timespan for the animation to the next snapshot. Leave empty to skip animations.
   *
   * This parameter is deprecated. The preferred way of setting transition duration is to add a `transition` node with `duration_ms` parameter on the root of the snapshot's tree.
   *
   * Note:
   * `transition_duration_ms` here refers to the transition from the CURRENT to the NEXT snapshot.
   * `duration_ms` in the `transition` node refers to the transition from the PREVIOUS to the CURRENT snapshot.
   */
  transition_duration_ms?: number;
}
export const SnapshotMetadata = {
  Defaults: {
    duration_ms: 1000,
  } satisfies SnapshotMetadata,
};

export interface Snapshot {
  /** Root of the node tree */
  root: MVSTree;
  /** Associated metadata */
  metadata: SnapshotMetadata;
  /** Optional animation */
  animation?: MVSAnimationTree;
}

/** MVSData with a single state */
export interface MVSData_State {
  kind?: 'single';
  /** Root of the node tree */
  root: MVSTree;
  /** Associated metadata */
  metadata: GlobalMetadata;
}

/** MVSData with multiple states (snapshots) */
export interface MVSData_States {
  kind: 'multiple';
  /** Ordered collection of individual states */
  snapshots: Snapshot[];
  /** Associated metadata */
  metadata: GlobalMetadata;
}

/** Top level of the MolViewSpec (MVS) data format. */
export type MVSData = MVSData_State | MVSData_States;

export const MVSData = {
  /** Currently supported major version of MolViewSpec format (e.g. 1 for version '1.0.8') */
  SupportedVersion: 1,

  /** Parse MVSJ (MolViewSpec-JSON) format to `MVSData`. Does not include any validation. */
  fromMVSJ(mvsjString: string): MVSData {
    const result: MVSData = JSON.parse(mvsjString);
    const major = majorVersion(result?.metadata?.version);
    if (major === undefined) {
      console.error('Loaded MVS does not contain valid version info.');
    } else if (major > (majorVersion(MVSData.SupportedVersion) ?? 0)) {
      console.warn(
        `Loaded MVS is of higher version (${result.metadata.version}) than currently supported version (${MVSData.SupportedVersion}). Some features may not work as expected.`,
      );
    }
    return result;
  },

  /** Encode `MVSData` to MVSJ (MolViewSpec-JSON) string. Use `space` parameter to control formatting (as with `JSON.stringify`). */
  toMVSJ(mvsData: MVSData, space?: string | number): string {
    return JSON.stringify(mvsData, undefined, space);
  },

  /** Encode `MVSData` to MVSX (MolViewSpec JSON zipped together with referenced assets). Automatically fetches all referenced assets unless specified otherwise in `options`. */
  async toMVSX(
    mvsData: MVSData,
    options?: {
      /** Explicitely define assets to be included in the MVSX (binary data or string with asset content).
       * If not specified, assets will be fetched automatically. */
      assets?: { [uri: string]: Uint8Array<ArrayBuffer> | string };
      /** Base URI for resolving relative URIs (only applies if `assets` not specified). */
      baseUri?: string;
      /** Do not include external resources (i.e. absolute URIs) in the MVSX (default is to include both relative and absolute URIs) (only applies if `assets` not specified). */
      skipExternal?: boolean;
      /** Optional cache for sharing fetched assets across multiple `toMVSX` calls (only applies if `assets` not specified). */
      cache?: { [absoluteUri: string]: Uint8Array<ArrayBuffer> | string };
      /** Fetch implementation for loading uncached assets (defaults to platform `fetch`).
       * Receives the resolved URI; can be used to support local files under Node. */
      fetch?: typeof globalThis.fetch;
    },
  ): Promise<Uint8Array<ArrayBuffer>> {
    let { assets, baseUri, skipExternal, cache, fetch: fetchAsset = globalThis.fetch } = options ?? {};
    mvsData = deepClone(mvsData);
    const uriParamNames = ['uri', 'url'];
    const trees = mvsData.kind === 'multiple' ? mvsData.snapshots.map((s) => s.root) : [mvsData.root];
    // Fetch assets:
    if (!assets) {
      assets = {};
      cache ??= {};
      const theWindowUrl = windowUrl();
      const uris = new Set<string>();
      for (const tree of trees) {
        findUris(tree, uriParamNames, uris);
      }
      for (const uri of uris) {
        if (skipExternal && isAbsoluteUri(uri)) continue;
        const resolvedUri = resolveUri(uri, baseUri, theWindowUrl)!;
        let content = cache[resolvedUri];
        if (content === undefined) {
          const response = await fetchAsset(resolvedUri);
          if (!response.ok)
            throw new Error(`Failed to fetch MVS asset ${resolvedUri}: ${response.status} ${response.statusText}`);
          content = cache[resolvedUri] = new Uint8Array(await response.arrayBuffer());
        }
        assets[uri] = content;
      }
    }
    // Replace URIs by asset names:
    const uriMapping: Record<string, string> = {};
    const namedAssets: { name: string; content: string | Uint8Array<ArrayBuffer> }[] = [];
    let counter = 0;
    for (const uri in assets) {
      const nameHint = uri
        .split('/')
        .pop()!
        .replace(/[^\w\.+-]/g, '_')
        .slice(0, 64);
      const assetName = `./assets/${counter++}-${nameHint}`;
      uriMapping[uri] = assetName;
      namedAssets.push({ name: assetName, content: assets[uri] });
    }
    for (const tree of trees) {
      replaceUris(tree, uriMapping, uriParamNames);
    }
    // Zip:
    return await createMVSX(mvsData, namedAssets);
  },

  /** Validate `MVSData`. Return `true` if OK; `false` if not OK.
   * If `options.noExtra` is true, presence of any extra node parameters is treated as an issue. */
  isValid(mvsData: MVSData, options: MVSValidationOptions = {}): boolean {
    return MVSData.validationIssues(mvsData, options) === undefined;
  },

  /** Validate `MVSData`. Return `undefined` if OK; list of issues if not OK.
   * If `options.noExtra` is true, presence of any extra node parameters is treated as an issue. */
  validationIssues(mvsData: MVSData, options: MVSValidationOptions = {}): string[] | undefined {
    const version = mvsData?.metadata?.version;
    if (typeof version !== 'string')
      return [`MVSData.metadata.version must be a string, not ${typeof version}: ${version}`];
    if (mvsData.kind === 'single' || mvsData.kind === undefined) {
      return snapshotValidationIssues(mvsData, options);
    } else if (mvsData.kind === 'multiple') {
      if (!Array.isArray(mvsData.snapshots)) return [`"snapshots" must be an array in MVS`];
      const issues: string[] = [];
      for (const [index, snapshot] of mvsData.snapshots.entries()) {
        // would use .flatMap if it didn't work in a completely unpredictable way
        const snapshotIssues = snapshotValidationIssues(snapshot, options, `snapshots[${index}]`);
        if (snapshotIssues) issues.push(...snapshotIssues);
      }
      if (issues.length > 0) return issues;
      else return undefined;
    } else {
      return [`MVSData.kind must be 'single' or 'multiple', not ${mvsData.kind}`];
    }
  },

  /** Return a human-friendly textual representation of `mvsData`. */
  toPrettyString(mvsData: MVSData): string {
    const type = mvsData.kind === 'multiple' ? 'multiple states' : 'single state';
    const title = mvsData.metadata.title !== undefined ? ` "${mvsData.metadata.title}"` : '';
    const trees =
      mvsData.kind === 'multiple'
        ? mvsData.snapshots.map((s, i) => `[Snapshot #${i}]\n${treeToString(s.root)}`).join('\n')
        : treeToString(mvsData.root);
    return `MolViewSpec ${type}${title} (version ${mvsData.metadata.version}, created ${mvsData.metadata.timestamp}):\n${trees}`;
  },

  /** Create a new MolViewSpec builder containing only a root node. Example of MVS builder usage:
   *
   * ```
   * const builder = MVSData.createBuilder();
   * builder.canvas({ background_color: 'white' });
   * const struct = builder.download({ url: 'https://www.ebi.ac.uk/pdbe/entry-files/download/1og2_updated.cif' }).parse({ format: 'mmcif' }).modelStructure();
   * struct.component().representation().color({ color: '#3050F8' });
   * console.log(MVSData.toPrettyString(builder.getState()));
   * ```
   */
  createBuilder(): Root {
    return createMVSBuilder();
  },

  /** Create a multi-state MVS data from a list of snapshots. */
  createMultistate(
    snapshots: Snapshot[],
    metadata?: Pick<GlobalMetadata, 'title' | 'description' | 'description_format'>,
  ): MVSData_States {
    return {
      kind: 'multiple',
      snapshots: [...snapshots],
      metadata: GlobalMetadata.create(metadata),
    };
  },

  /** Convert single-state MVSData into multi-state MVSData with one state. */
  stateToStates(state: MVSData_State): MVSData_States {
    return {
      kind: 'multiple',
      metadata: state.metadata,
      snapshots: [
        {
          metadata: {
            title: state.metadata.title,
            description: state.metadata.description,
            description_format: state.metadata.description_format,
            key: undefined,
            duration_ms: SnapshotMetadata.Defaults.duration_ms,
          },
          root: state.root,
        },
      ],
    };
  },
};

/** Get the major version from a semantic version string, e.g. '1.0.8' -> 1 */
function majorVersion(semanticVersion: string | number): number | undefined {
  if (typeof semanticVersion === 'string') return parseInt(semanticVersion.split('.')[0]);
  if (typeof semanticVersion === 'number') return Math.floor(semanticVersion);
  console.error(`Version should be a string, not ${typeof semanticVersion}: ${semanticVersion}`);
  return undefined;
}

function snapshotValidationIssues(
  snapshot: MVSData_State | Snapshot,
  options: MVSValidationOptions = {},
  path = '',
): string[] | undefined {
  if (!snapshot || typeof snapshot !== 'object') return [`${path || 'Snapshot'} must be an object`];
  if (snapshot.root === undefined) return [`"root" missing in snapshot`];
  const state = treeValidationIssues(MVSTreeSchema, snapshot.root, options);
  const animation =
    'animation' in snapshot && snapshot.animation !== undefined
      ? treeValidationIssues(MVSAnimationSchema, snapshot.animation, options)
      : undefined;
  const issues = [...(state ?? []), ...(animation ?? [])];
  const nameOptions = { getSymbol: options.getMolQLSymbol };
  const rootPath = path ? `${path}.root` : 'root';
  if (!state) {
    issues.push(...(molQLValidationIssues(snapshot.root, { ...nameOptions, schema: MVSTreeSchema }, rootPath) ?? []));
  }
  if (!animation && 'animation' in snapshot && snapshot.animation !== undefined) {
    const animationPath = path ? `${path}.animation` : 'animation';
    issues.push(
      ...(molQLValidationIssues(snapshot.animation, { ...nameOptions, schema: MVSAnimationSchema }, animationPath) ??
        []),
    );
  }
  return issues.length ? issues : undefined;
}

/** Return the current universal time, in ISO format, e.g. '2023-11-24T10:45:49.873Z' */
function utcNowISO(): string {
  return new Date().toISOString();
}

function isAbsoluteUri(uri: string): boolean {
  try {
    const url = new URL(uri);
    return !!url.protocol;
  } catch {
    return false;
  }
}
