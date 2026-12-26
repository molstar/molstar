/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the loads take and return (plugin › Loading): one result shape for every load, the sources (exactly one each,
// typed), the format a feature declares, the `loaded` event and the load actions Home reads.

import type { StructOrigin } from '../commands/types.js';
import type { Ref } from '../models/scene-types.js';
import type { StructIssue } from '../reporting/log.js';
import type { MissingPart } from '../session/types.js';

/** The hierarchy presets a load builds itself (plugin › Loading): the first assembly else the model, a model, all. */
export const HierarchyPresets = ['default', 'model', 'all-models'] as const;

/** A preset named at load: an id, or an id with its params. */
export type PresetChoice = string | { readonly id: string; readonly params?: object };

/** A root structure's type, v5's `type` (its params as the engine's `RootStructureDefinition` takes them). */
export interface StructureType {
  readonly name: 'auto' | 'model' | 'assembly' | 'symmetry' | 'symmetry-mates' | 'symmetry-assembly';
  readonly params?: object;
}

/** What every structure load takes beside its source. */
export interface StructureLoadOptions {
  /** v5's structure type: `auto` (the hierarchy's), a model, an assembly, symmetry; it wins over `assembly`. */
  readonly type?: StructureType;
  readonly label?: string;
  /** A hierarchy preset: `default` (the first assembly, else the model), `model`, `all-models`. */
  readonly hierarchy?: PresetChoice;
  /** A representation preset id; default `config.presets.defaultRepresentation`. */
  readonly preset?: PresetChoice;
  readonly assembly?: string;
  /** Models as frames of one structure, or each its own structure (F-TRAJ-5). */
  readonly models?: 'frames' | 'structures';
  /** Loads again what is loaded already (EC-50). */
  readonly copy?: boolean;
  /** `false`: no representation preset, no reader's visuals (v5's `visuals`: "Add default visuals"); default on. */
  readonly visuals?: boolean;
}

/** A file's, a URL's or data's load: the format's read params, a particle list's source form (plugin › Particles). */
export interface ReadParams {
  readonly params?: object;
}

export type EntrySource = 'pdb' | 'pdb-ihm' | 'swissmodel' | 'afdb' | 'model-archive' | 'pubchem' | (string & {});

/** `data.load-entry`: v5's `DownloadStructure`, flat (plugin › Loading › Entries). */
export interface LoadEntryArgs extends StructureLoadOptions {
  /** Ids, or one text of ids separated by commas or spaces (EC-53); the form's default is the source's example. */
  readonly ids: string | readonly string[];
  /** Default `pdb`. */
  readonly source?: EntrySource;
  /** The server (`pdbe`, `rcsb`, `pdbj`); default `config.data.providers.pdb` where the source has it, else its first. */
  readonly provider?: string;
  /** PDBe's file: `updated-bcif` (default), `updated`, `archival`. */
  readonly variant?: 'updated-bcif' | 'updated' | 'archival' | (string & {});
  /** RCSB's, PDB-IHM's and AlphaFold DB's file: `bcif` (default) or `cif`. */
  readonly encoding?: 'cif' | 'bcif' | (string & {});
  /** Every id into one trajectory, its models the frames (v5's; mmCIF sources). */
  readonly asTrajectory?: boolean;
}

export interface LoadUrlArgs extends StructureLoadOptions, ReadParams {
  readonly url: string;
  /** A format id, `zip` (each of the archive's files) or `gzip` (the file inflated), v5's; none or `auto`: detected. */
  readonly format?: string;
  readonly binary?: boolean | 'auto';
}

export interface LoadDataArgs extends StructureLoadOptions, ReadParams {
  /** Text, base64 text (`binary: true`) or bytes. */
  readonly data: string | Uint8Array;
  /** `auto`: by the content. A run from outside the types that names none is read as mmCIF. */
  readonly format: string;
  readonly binary?: boolean;
}

/** `data.download`: v5's `Download` (the tree's root's), its data node and nothing read from it. */
export interface DownloadArgs {
  readonly url: string;
  /** The node's label; empty: the URL. */
  readonly label?: string;
  /** Text (default) or bytes; ignored with `asResponse`. */
  readonly isBinary?: boolean;
  /** Hold the bytes for a reader to read as text or binary (default `true`). */
  readonly asResponse?: boolean;
  /** `auto` (default): gzip data inflated, told by its bytes; `none`: as received. */
  readonly decompress?: 'auto' | 'none';
}

/** `data.download`'s result: the data node made. */
export interface DownloadResult extends LoadResult {
  readonly ref: Ref;
}

/** A picked or dropped file: a DOM `File`, or its name and bytes (headless). */
export type LoadFile = File | { readonly name: string; readonly bytes: Uint8Array };

export interface LoadFilesArgs extends StructureLoadOptions, ReadParams {
  readonly files: readonly LoadFile[];
  readonly format?: string;
}

/** Where one part of a trajectory comes from: a URL or a file, exactly one (EC-244). */
export type TrajectorySource =
  | { readonly url: string; readonly file?: never; readonly format?: string; readonly binary?: boolean }
  | { readonly file: LoadFile; readonly url?: never; readonly format?: string; readonly binary?: never };

export interface LoadTrajectoryArgs {
  /** A model or a topology. */
  readonly model: TrajectorySource;
  readonly coordinates: TrajectorySource;
  /** A periodic boxes file (NAMD `.xsc`). */
  readonly box?: TrajectorySource;
  readonly label?: string;
  readonly preset?: PresetChoice;
  readonly copy?: boolean;
}

/** `data.add-trajectory`: a model (or topology) and coordinates already in the tree, by their refs (v5's `AddTrajectory`). */
export interface AddTrajectoryArgs {
  readonly model: string;
  readonly coordinates: string;
  readonly label?: string;
  readonly preset?: PresetChoice;
}

/** `data.load-mvs`'s options beside its source. */
export interface LoadMvsOptions {
  /** `apply` the file's camera (default), `keep` the current one, or only follow its target (`orientation`). */
  readonly camera?: 'apply' | 'keep' | 'orientation';
  /** `replace` the story (default) or `append` to it (EC-58). */
  readonly snapshots?: 'replace' | 'append';
  /** The key or index of the step shown first; default the first. */
  readonly firstSnapshot?: string | number;
  /** The Mol* MolViewSpec extensions; default `config.mvs.extensions`. */
  readonly extensions?: boolean;
  readonly copy?: boolean;
  /** The background (`0x121419`) of a step whose document names none; default MolViewSpec's own, white. */
  readonly background?: number;
  /**
   * What cannot be read or made is an issue and the rest is there, in every step of a story: one still told without a
   * file of it (`models.snapshots.missing`). Default: it fails the load, or the step, and nothing of it is there.
   */
  readonly partial?: boolean;
  /**
   * The app's document of this name (plugin › Loading › MolViewSpec › A document of an app): one scene written again as
   * the app changes. A load under the name again writes what the document says differently from its last load and leaves
   * the rest alone: what commands and people made or changed, the focus, the canvas and the camera but for what the
   * document names, the story. What fails is an issue, the rest is there.
   */
  readonly document?: string;
  /**
   * With `document`: whose reads its addresses are. Default: a file's, which a stranger may have written. `url`, `person`
   * or `host` for a document the app wrote itself; never more than who runs the command. Take care: `person` and `host`
   * reach the private network of whoever looks (a server on their own machine, a company's inner one).
   */
  readonly readAs?: 'url' | 'person' | 'host';
  /**
   * With `document`: its structures go on in the palette one after another, also those of one load: for a document that
   * was built for this scene. Without it they are colored as MolViewSpec's viewers do (those of one load alike), so
   * that a published document looks as it was made.
   */
  readonly structuresApart?: boolean;
  /** With `document`: read again what failed before (else it waits until the document says it differently). */
  readonly retry?: boolean;
}

/** `data.load-mvs`: a URL, data (`.mvsj` text, or `.mvsx` bytes) or a file, exactly one (EC-244). */
export type LoadMvsArgs = LoadMvsOptions &
  (
    | { readonly url: string; readonly data?: never; readonly file?: never }
    | { readonly data: string | Uint8Array; readonly url?: never; readonly file?: never }
    | { readonly file: LoadFile; readonly url?: never; readonly data?: never }
  );

/** One result shape for every load (plugin › Loading). */
export interface LoadResult {
  /** The new scene nodes, with their kinds. */
  readonly made: readonly { readonly ref: Ref; readonly kind: string; readonly label: string }[];
  /** The structures made. */
  readonly structures: readonly Ref[];
  /** What it did not load and why (an entry loaded already: "Load a copy", EC-50; `refs`: its nodes in the scene). */
  readonly skipped: readonly { readonly what: string; readonly reason: string; readonly refs?: readonly Ref[] }[];
  readonly issues: readonly StructIssue[];
  /** What it made is out of view, and the camera was left where somebody put it. */
  readonly outOfView?: true;
  /** What of a session it opened is not there, each named with why. */
  readonly missing?: readonly MissingPart[];
}

/** `data.load-mvs`'s result. */
export interface LoadMvsResult extends LoadResult {
  /** A newer update of the same document took its place before its turn: nothing of it is shown, and that is no failure. */
  readonly overtaken?: true;
  /** The document as it came (a `.mvsj` or an `.mvsx`), for a Download; its bytes are held as long as this is. */
  readonly file?: () => File;
}

/** The files dispatcher's result: what each file became. */
export interface LoadFilesResult extends LoadResult {
  readonly opened: readonly {
    readonly name: string;
    readonly as: 'session' | 'mvs' | 'svs' | 'script' | 'data' | 'unknown';
  }[];
}

export const FormatCategories = [
  'structure',
  'trajectory-topology',
  'coordinates',
  'volume',
  'particles',
  'shape',
  'session',
  'mvs',
  'svs',
  'script',
  'other',
] as const;
export type FormatCategory = (typeof FormatCategories)[number];

/** A format a feature or an extension reads (`StructFeature.formats`; a lazy stub's `stub.formats`). */
export interface StructFormat {
  readonly id: string;
  readonly label: string;
  readonly category: FormatCategory;
  /** Lower case, without the dot. */
  readonly extensions: readonly string[];
  readonly binary: boolean;
  /** Whether the first bytes are of this format (detection's last step). */
  sniff?(head: Uint8Array): boolean;
  /** The command a file of this format opens through (`session.open`, `data.load-mvs`), with `{ url | data | file }`. */
  readonly command?: string;
}

/** A row of `plugin.models.formats`: who reads it and whether it is here now. */
export interface RegisteredFormat extends StructFormat {
  /** `engine` for the engine's own readers, else the feature or extension id. */
  readonly owner: string;
  readonly state: 'built-in' | 'loaded' | 'lazy';
  /** An engine reader's place in the engine's auto order (its priority, then registration): v5's choice among a name's. */
  readonly rank?: number;
  /** An engine reader's own test on the first bytes (v5's `isApplicable`), by the file's name; none: it applies. */
  readonly applies?: (name: string, head: Uint8Array) => boolean;
}

/** An entry of the load-action registry: a command, drawn by Home as a well (plugin › Loading › Actions). */
export interface LoadAction {
  readonly command: string;
  readonly title: string;
  readonly description: string;
  readonly order: number;
  /** The args the command runs with beside the form's (`data.run-action`'s `action`). */
  readonly args?: object;
}

/** `loaded` (plugin › Behaviors › Events): a load done, after its step is recorded; never for a replay. */
export interface LoadEvent {
  /** Who asked: a behavior's runs on it carry it. */
  readonly origin: StructOrigin;
  /** The scene was empty before it. */
  readonly first: boolean;
  /** It set the camera itself (a session, a MolViewSpec file that keeps its camera). */
  readonly camera: boolean;
  /** What it made is out of view and the camera is somebody's: `frame-on-load` shows it where a person asked for it. */
  readonly outOfView?: 'shown' | 'left';
  readonly made: readonly { readonly ref: Ref; readonly kind: string }[];
  readonly structures: readonly Ref[];
  readonly skipped: readonly { readonly what: string; readonly reason: string }[];
  readonly issues: readonly StructIssue[];
}

declare module '../behaviors/types.js' {
  interface StructEventTable {
    readonly loaded: LoadEvent;
  }
}
