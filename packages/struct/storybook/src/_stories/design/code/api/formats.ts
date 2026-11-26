/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// One load pipeline: every load a command with one result shape; the format registry; the load-action registry Home
// reads; the session summary and the annotation offer. Follows the formats design (with the commands design's `data` area and
// the presets design: loads take `hierarchy` and `preset`).

import type { ReadonlyState } from '@molstar/core/reactive';
import type { StructIssue } from './reporting.js';
import type { Ref } from './target.js';

/** A preset named at load: an id, or an id with its params. */
export type PresetChoice = string | { id: string; params?: object };

/** What every structure load takes beside its source. */
export interface StructureLoadOptions {
  label?: string;
  /** A hierarchy preset id ('default', 'all-models', 'unit-cell', …). */
  hierarchy?: PresetChoice;
  /** A representation preset id; default `config.presets.defaultRepresentation`. */
  preset?: PresetChoice;
  assembly?: string;
  /** Models as frames or as structures (F-TRAJ-5). */
  models?: 'frames' | 'structures';
}

export type EntrySource = 'pdb' | 'pdb-ihm' | 'afdb' | 'model-archive' | (string & {});

export interface LoadEntryArgs extends StructureLoadOptions {
  ids: readonly string[];
  /** Default 'pdb'. */
  source?: EntrySource;
  /** The database provider (F-LOAD-13); default `config.data.providers`. */
  provider?: string;
}

export interface LoadUrlArgs extends StructureLoadOptions {
  url: string;
  /** Default 'auto'. */
  format?: string;
  binary?: boolean | 'auto';
  /** The format's read params: a particle list's source form (tomograms, pixel size, …). */
  params?: object;
}

export interface LoadDataArgs extends StructureLoadOptions {
  /** Text or base64. */
  data: string | Uint8Array;
  format: string;
  binary?: boolean;
  /** The format's read params: a particle list's source form (tomograms, pixel size, …). */
  params?: object;
}

export interface LoadFilesArgs extends StructureLoadOptions {
  files: readonly (File | { name: string; bytes: Uint8Array })[];
  format?: string;
  /** The format's read params: a particle list's source form (tomograms, pixel size, …). */
  params?: object;
}

export interface LoadTrajectoryArgs {
  model: { url?: string; file?: File; format: string };
  coordinates: { url?: string; file?: File; format: string };
  box?: { url?: string; file?: File; format: string };
}

export interface LoadVolumeArgs {
  /** The entry's map from the density server, or EMDB. */
  source?: 'xray' | 'emdb' | (string & {});
  id?: string;
  url?: string;
  file?: File;
  data?: string | Uint8Array;
  format?: string;
  /** Default 1.5 σ. */
  isoLevel?: { value: number; unit: 'sigma' | 'absolute' };
  /** `auto`: refused past `config.data.volume.maxBytes` (stream it: `volume.set-streaming`); `whole` reads it anyway. */
  mode?: 'auto' | 'whole';
  /** Which volume of a multi-volume file. */
  entry?: number;
}

export interface LoadMvsArgs {
  url?: string;
  data?: string | Uint8Array;
  file?: File;
  camera?: 'apply' | 'keep' | 'orientation';
  snapshots?: 'replace' | 'append';
  firstSnapshot?: string;
  extensions?: boolean;
}

export interface LoadSvsArgs {
  url?: string;
  data?: string | Uint8Array;
  file?: File;
}

/** One result shape for every load. */
export interface LoadResult {
  /** The new nodes, with their kinds. */
  made: readonly { ref: Ref; kind: string; label: string }[];
  /** The structures made, by ref. */
  structures: readonly Ref[];
  /** What it did not load and why (an entry already loaded: "Load a copy"). */
  skipped: readonly { what: string; reason: string }[];
  issues: readonly StructIssue[];
}

/** The files dispatcher's result: what each file became. */
export interface LoadFilesResult extends LoadResult {
  opened: readonly { name: string; as: 'session' | 'mvs' | 'svs' | 'script' | 'data' | 'unknown' }[];
}

export type FormatCategory =
  | 'structure'
  | 'trajectory-topology'
  | 'coordinates'
  | 'volume'
  | 'particles'
  | 'shape'
  | 'session'
  | 'mvs'
  | 'svs'
  | 'script';

/** A format a feature or an extension reads (`StructFeature.formats`). */
export interface StructFormat {
  id: string;
  label: string;
  category: FormatCategory;
  extensions: readonly string[];
  binary: boolean;
  sniff?(head: Uint8Array): boolean;
  /** Its read params, the source form a list's inspector edits after the load. */
  params?: object;
}

/** `plugin.models.formats`: what the plugin can read now, with lazy extensions' stubs. */
export type FormatsModel = ReadonlyState<
  readonly (StructFormat & { owner: string; state: 'built-in' | 'loaded' | 'lazy' })[]
>;

/** An entry of the load-action registry: a command, drawn by Home as a well. */
export interface LoadAction {
  command: string;
  title: string;
  description: string;
  order: number;
  when?: true | string;
}

export type LoadActionsModel = ReadonlyState<readonly LoadAction[]>;

/** `plugin.models.session.summary`: the current session as data, absent while nothing is loaded. */
export type SessionSummaryModel = ReadonlyState<
  | {
      title: string;
      file?: string;
      dirty: boolean;
      issues: readonly StructIssue[];
      counts: { structures: number; atoms: number; volumes: number };
      /** Home's line: "1CBS · 3,624 atoms". */
      line: string;
    }
  | undefined
>;

/** `plugin.models.annotations`: offered once per structure loaded by a person; never saved. */
export type AnnotationsModel = ReadonlyState<
  readonly { structure: Ref; annotation: string; title: string; state: 'offered' | 'shown' | 'dismissed' }[]
>;
