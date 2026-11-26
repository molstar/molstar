/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The session as one `repr` tree in the `molstar-session` language, snapshots as steps over its levels, the archive,
// the v5 translator. Follows the session design (with the commands design's `session` and `snapshot` areas and
// the persistence design's storage forms).

import type { ReadonlyState } from '@molstar/core/reactive';
import type { Node, Params } from '@molstar/core/repr/tree';
import type { SessionLevel } from './config.js';
import type { SessionSummaryModel } from './formats.js';
import type { StructIssue } from './reporting.js';

/** A session tree's node: `@molstar/core/repr`'s. */
export type SessionNode = Node;

/** `session.open`: exactly one source (two is `invalid`, naming both). */
export interface SessionOpenArgs {
  file?: File | { name: string; bytes: Uint8Array };
  url?: string;
  data?: string | Uint8Array;
  /** With `id`: a session kept in the browser, or on a state server. */
  from?: 'storage' | 'server';
  id?: string;
  confirm?: boolean;
}

export interface SessionSaveArgs {
  /** Default `config.session.form`. */
  form?: 'archive' | 'tree';
  /** Default `config.session.include`. */
  include?: readonly SessionLevel[];
  /** A file (the `files` port), or the browser's store. */
  to?: 'file' | 'storage';
  title?: string;
}

/** A file the plugin made: what the `files` port saves (Node: returned). */
export interface SavedFile {
  name: string;
  bytes: Uint8Array;
  issues: readonly StructIssue[];
}

/** What an open made and what it could not. */
export interface SessionOpenReport {
  opened: boolean;
  cells: number;
  placeholders: number;
  issues: readonly StructIssue[];
}

/** What an open could not make: kept and saved back unchanged. */
export interface SessionPlaceholder {
  readonly parent: string;
  readonly node: Node;
  /** A kind the composition lacks, a held file missing, a read refused. */
  readonly reason: string;
}

/** `plugin.models.session`: the open's state; Home's summary joins with Home's view. */
export interface SessionModel {
  readonly placeholders: ReadonlyState<readonly SessionPlaceholder[]>;
  readonly lastOpen: ReadonlyState<SessionOpenReport | undefined>;
  readonly summary: SessionSummaryModel;
}

/** A step of the story. */
export interface SnapshotStep {
  /** Its key: `#key` links between steps. */
  key: string;
  title: string;
  /** Markdown, with command links (the markdown design). */
  description: string;
  durationMs?: number;
  /** An asset id. */
  image?: string;
  include: readonly SessionLevel[];
  form: 'patch' | 'full';
}

/** `plugin.models.snapshots`. */
export interface SnapshotsModel {
  readonly steps: ReadonlyState<readonly SnapshotStep[]>;
  readonly current: ReadonlyState<string | undefined>;
  readonly playing: ReadonlyState<boolean>;
  /** The last removal, for Restore step (`config.snapshot.restoreMs`). */
  readonly lastRemoved: ReadonlyState<SnapshotStep | undefined>;
}

/** A node kind a feature or extension owns in the session (`StructFeature.session.kinds`). */
export interface SessionKind {
  /** Namespaced by its owner: `anvil:membrane-orientation`. */
  kind: string;
  params?: Params;
}

/** A v5 cell as the translator reads it. */
export interface V5Cell {
  transformer: string;
  ref: string;
  params: Params;
}

export interface V5TranslatorContext {
  /** A node of the session language. */
  node(kind: string, params?: Params): SessionNode;
  issue(issue: StructIssue): void;
}

/** One extension's part of reading v5 sessions, by v5 transformer id. */
export interface V5Translator {
  v5: string;
  to(cell: V5Cell, ctx: V5TranslatorContext): SessionNode | undefined;
}

/** `@molstar/struct-plugin/session/v5`: pure, headless; never writes v5. */
export declare function translateV5(
  file: unknown,
  options?: { translators?: readonly V5Translator[] },
): { session: SessionNode; issues: readonly StructIssue[] };

/** The session language's codecs: JSON by default, MessagePack for large columns, S-expressions for inspection. */
export declare const sessionCodecs: {
  readonly json: { encode(session: SessionNode): string; decode(text: string): SessionNode };
  readonly msgpack: { encode(session: SessionNode): Uint8Array; decode(bytes: Uint8Array): SessionNode };
  readonly sexpr: { print(session: SessionNode): string };
};
