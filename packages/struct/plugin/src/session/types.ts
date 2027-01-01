/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The session's types and configuration (plugin › Session): its levels, what a feature brings to it (the transformers
// it builds through, kinds it owns, v5 translators), the save and open results, `config.session.*` and
// `config.snapshot.*`.

import type { Node, Params } from '@molstar/core/repr/tree';
import type { StateTransformer } from '@molstar/core/state';
import type { NotRestored } from '../commands/checkpoint.js';
import type { StructIssue } from '../reporting/log.js';
import type { StructFeatureContext } from '../spec.js';

/** The session's levels by name; `camera` is the `view` level's cameras. */
export type SessionLevel = 'data' | 'scene' | 'behaviors' | 'sequences' | 'selections' | 'camera';

export const SessionLevels: readonly SessionLevel[] = [
  'data',
  'scene',
  'behaviors',
  'sequences',
  'selections',
  'camera',
];

/** A session tree's node: `@molstar/core/repr`'s. */
export type SessionNode = Node;

/** A node kind a feature owns in the session, beside the transformers' (`anvil:membrane-orientation`). */
export interface SessionKind {
  /** Namespaced by its owner. */
  readonly kind: string;
  readonly params?: Params;
  /**
   * A transformer's kind whose params are its input's (a shape representation's are its shape's): the names a saved
   * cell has are not checked against those it has with no input (plugin › Session › Data).
   */
  readonly open?: boolean;
}

/** A v5 cell as the translator reads it. */
export interface V5Cell {
  readonly transformer: string;
  readonly ref: string;
  readonly params: Params;
}

export interface V5TranslatorContext {
  /** A node of the session language. */
  node(kind: string, params?: Params): SessionNode;
  issue(issue: StructIssue): void;
}

/** One part's reading of v5 cells, by v5 transformer id. */
export interface V5Translator {
  readonly v5: string;
  to(cell: V5Cell, ctx: V5TranslatorContext): SessionNode | undefined;
}

/**
 * A feature's transformers that come with a chunk. Its kinds are listed nowhere before: a session naming a kind that
 * nothing here makes asks each such feature, so none can be forgotten (plugin › Session › Data).
 */
export interface LateTransformers {
  /** Whether a kind (or a v5 transformer id) looks like its own: asked first. Only an order: a guess never needed. */
  likely?(kind: string): boolean;
  /** Loads the chunk and registers what it brings with the engine, once; a failed load is tried again by the next. */
  load(ctx: StructFeatureContext): Promise<void>;
  /** What it brought to this plugin; none before it loaded. */
  loaded(ctx: StructFeatureContext): readonly StateTransformer[] | undefined;
}

/** What a feature brings to the session (`StructFeature.session`). */
export interface FeatureSession {
  /**
   * The engine transformers it builds cells through: each a kind of the `data` level. A format's are not repeated
   * here: they are its provider's (`DataFormatProvider.transformers`).
   */
  readonly transformers?: readonly StateTransformer[];
  readonly kinds?: readonly SessionKind[];
  readonly translate?: readonly V5Translator[];
  /** Transformers in a chunk of the feature's (plugin › Session › Data): a file with a cell nothing here makes loads it. */
  readonly late?: LateTransformers;
  /**
   * Whether an opened session keeps this cell when it failed to build, with what is below it, instead of a placeholder:
   * one its feature tries again.
   */
  keepsFailed?(ref: string): boolean;
}

/** `session.open`: exactly one source. */
export interface SessionOpenArgs {
  file?: { name: string; bytes: Uint8Array };
  data?: string | Uint8Array;
  url?: string;
  from?: 'storage' | 'server';
  id?: string;
  confirm?: boolean;
}

export interface SessionSaveArgs {
  form?: 'archive' | 'tree';
  include?: readonly SessionLevel[];
  to?: 'file' | 'storage';
  /** Of the session and its file; none: the session has its story's (`plugin.models.snapshots.title`). */
  title?: string;
  /** A picture of the view in the file (v5's image): a PNG data URL the caller made (the Export view's, small). */
  thumbnail?: string;
  /** How long it shows as a step of a story (v5's durationInMs). */
  durationMs?: number;
  /** The story plays when the session is opened (v5's play on load). */
  playOnLoad?: boolean;
}

/** A file the plugin made: what the files port saves (Node: returned). */
export interface SavedFile {
  readonly name: string;
  readonly bytes: Uint8Array;
  readonly issues: readonly StructIssue[];
}

/** What an open made and what it could not. */
/** A part of a session that could not be made; `isRead`: a read failed, so opening it again may do. */
export interface MissingPart extends NotRestored {
  readonly isRead?: boolean;
}

export interface SessionOpenReport {
  readonly opened: boolean;
  readonly cells: number;
  readonly placeholders: number;
  /** What could not be made and is there as failed: an app's document tries it again. */
  readonly failed?: number;
  readonly issues: readonly StructIssue[];
  /** What of it is not there, each named with why. */
  readonly missing?: readonly MissingPart[];
  /** The session asks its story to play (v5's play on load): `session.open` plays it. */
  readonly playOnLoad?: boolean;
  /** Its title: the story is called so once it is open. */
  readonly title?: string;
}

/** `config.session` and `config.snapshot` (plugin › Configuration). */
export interface SessionConfig {
  session: {
    /** 'auto': `archive` when a held file exists, else `tree`. */
    form: 'auto' | 'archive' | 'tree';
    /** 1 GiB: the held files of one archive together. */
    maxHeldBytes: number;
    /** data, scene, behaviors, sequences, selections, camera. */
    include: readonly SessionLevel[];
    /** 'patch' (a full state past `fullRatio` of the base's nodes) or always 'full'. */
    stepForm: 'patch' | 'full';
    /** 0.5: a step's patch larger than this share of its base's nodes is written whole. */
    fullRatio: number;
    /** 'json'; 'msgpack' always; 'auto': MessagePack when a column passes `inlineMaxBytes`. */
    encoding: 'json' | 'msgpack' | 'auto';
    /** 64 kB: past it, a string or column is an asset (raw data always is). */
    inlineMaxBytes: number;
    /** 'asset': a non-serializable input's bytes saved when at hand; 'placeholder': saved as "not saved". */
    unsavedInputs: 'asset' | 'placeholder';
    /** false: a URL asset's request headers and body are not saved (they carry secrets). */
    keepRequestHeaders: boolean;
    /**
     * The state server `session.upload` posts to (v5's remote states: `<server>/set?name=…&description=…`, the state
     * as JSON); none by default: no upload.
     */
    stateServer?: string;
  };
  snapshot: {
    /** data, scene, camera: what Add includes. */
    include: readonly SessionLevel[];
    /** 1,500 ms: a step's duration when it names none. */
    playDelayMs: number;
    /**
     * 8,000: how long the last removal can be restored (`snapshot.restore-removed`); a viewer sets it from its one
     * restore time (`viewerSpec.restoreMs`).
     */
    restoreMs: number;
  };
}

export function SessionConfigDefaults(): SessionConfig {
  return {
    session: {
      form: 'auto',
      maxHeldBytes: 1024 * 1024 * 1024,
      include: ['data', 'scene', 'behaviors', 'sequences', 'selections', 'camera'],
      stepForm: 'patch',
      fullRatio: 0.5,
      encoding: 'auto',
      inlineMaxBytes: 64 * 1024,
      unsavedInputs: 'asset',
      keepRequestHeaders: false,
    },
    snapshot: { include: ['data', 'scene', 'camera'], playDelayMs: 1500, restoreMs: 8000 },
  };
}
