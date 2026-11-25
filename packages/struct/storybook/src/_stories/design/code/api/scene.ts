/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The scene as data derived from the engine's state tree, per changed cell; the kind registry; components as targets;
// the custom-property lifecycle. Follows the scene-model design (with the plugin-context design's `scene`, `cells`,
// `properties`, `volumes` and `particles` rows).

import type { ReadonlyState } from '@molstar/core/reactive';
import type { AssetManager } from '@molstar/core/util/assets';
import type { StructIssue } from './reporting.js';
import type { Ref, Target } from './target.js';

/** A node of the scene: a structure, component, representation, volume, …, or an extension's kind. */
export interface SceneNode {
  /** The cell's ref: stable across saves, opens and switches. A lazy group's row: `<structure>/<group>/<key>`. */
  id: Ref;
  kind:
    | 'structure'
    | 'component'
    | 'representation'
    | 'volume'
    | 'volume-representation'
    | 'shape'
    | 'particles'
    | 'particles-representation'
    | 'particles-cell'
    | 'measurement'
    | 'sequence'
    | 'looks'
    /** A lazy group's rows (`children(structure, 'entities')`): not cells. */
    | 'entity'
    | 'chain'
    | `ext:${string}`;
  /** The scene parent (hidden cells are skipped). */
  parent?: Ref;
  /** Its group under a structure ('components', 'other', 'entities'), from its kind. */
  group?: string;
  /** The plain label; a collision suffix is the view's (`sceneDisplayLabels`). */
  label: string;
  /** 'preset:<id>', an MVS node's ref, an extension's. */
  tags: readonly string[];
  visible: boolean;
  state: 'ok' | 'pending' | 'error';
  error?: StructIssue;
  /** A row whose data comes from a service. */
  fetch?: { state: 'fetching' | 'failed'; label: string };
  /** The command that opens its view; may be async (fetch, then open). */
  opens?: string;
  /** The cell's version: caches key on it. */
  version: number;
}

/** Counts and kinds of a node, computed lazily and cached by version. */
export interface SceneFacts {
  atoms: number;
  residues: number;
  chains: readonly { id: string; label: string; entity: string }[];
  entities: readonly { id: string; label: string; kind: string }[];
  ligands: readonly { name: string; label: string; count: number }[];
  models: number;
}

/** `plugin.models.scene`. */
export interface SceneModel {
  /** Structures (by trajectory), volumes, shapes, particles, measurements. */
  readonly roots: ReadonlyState<readonly SceneNode[]>;
  node(id: Ref): ReadonlyState<SceneNode | undefined>;
  /** Lazy groups computed on first read. */
  children(id: Ref, group?: string): ReadonlyState<readonly SceneNode[]>;
  facts(id: Ref): ReadonlyState<SceneFacts | 'pending'>;
  /** A lazy group's state. */
  group(id: Ref, group: string): ReadonlyState<{ state: 'idle' | 'pending' | 'ready'; count?: number }>;
  /** The current structures (F-STRUCT-8, `config.scene.current.rule`). */
  readonly current: ReadonlyState<readonly Ref[]>;
  /** The kind registry. */
  readonly kinds: ReadonlyState<readonly SceneKind[]>;
}

/** A read-only view of an engine cell, as a kind matches it. */
export interface CellView {
  ref: Ref;
  /** The transformer's id ('anvil:membrane'). */
  transformer: string;
  params: object;
  /** The tree parent. */
  parent: Ref | undefined;
  /** The structure the cell hangs from, when it does. */
  structureRef: Ref | undefined;
  /** The type of the cell's object. */
  objectType: string;
  /** The object's label, or the transformer's name while it has none. */
  objectLabel: string;
}

/** Which cells become which nodes (`StructFeature`'s kinds, an extension's scene row). */
export interface SceneKind {
  kind: SceneNode['kind'];
  match(cell: CellView): boolean;
  /** Where the node sits; undefined: a root. */
  parent(cell: CellView): Ref | 'skip-to-parent' | undefined;
  label(cell: CellView): string;
  facts?(cell: CellView): SceneFacts;
  /** Under a structure: 'components', 'other', … */
  group?: string;
  /** The command id that opens its view. */
  opens?(cell: CellView): string | undefined;
}

/** What `contents.get` answers: a structure's facts and its entities with their chains, each with its eye. */
export interface StructureContents {
  facts: SceneFacts;
  entities: readonly {
    id: Ref;
    label: string;
    kind: string;
    visible: boolean;
    chains: readonly { id: Ref; label: string; visible: boolean }[];
  }[];
}

/** A component is what it selects, not the atoms it selected (named apart from the `Component` feature). */
export interface SceneComponent {
  /** A keyword, an address or a query; a bundle only past `config.component.fromSelection.maxRanges`. */
  target: Target;
  label: string;
  /** 'preset:<id>' for a preset's, none for a person's. */
  tags: readonly string[];
  options?: { nullIfEmpty?: boolean };
}

/** "1CBS" and "1CBS (2)": the view's suffix for siblings of one label, never stored. */
export declare function sceneDisplayLabels(siblings: readonly SceneNode[]): ReadonlyMap<Ref, string>;

export type PropertyStatus =
  | { state: 'absent' }
  | { state: 'computing'; progress?: number }
  | { state: 'ready' }
  | { state: 'failed'; issue: StructIssue };

/** `plugin.models.properties`: custom properties per structure, attached on demand. */
export interface PropertiesModel {
  status(structure: Ref, property: string): ReadonlyState<PropertyStatus>;
  /** Attaches it if absent; resolves when ready. `assets`: the run's own (`ctx.assets`), so a fetching provider is judged by the run's scope. */
  ensure(
    structure: Ref,
    property: string,
    options?: { signal?: AbortSignal; assets?: AssetManager },
  ): Promise<PropertyStatus>;
  cancel(structure: Ref, property: string): void;
}

/** `plugin.models.cells`: the engine's state tree, read-only, for the state tree page. */
export interface CellsModel {
  readonly root: ReadonlyState<Ref>;
  cell(ref: Ref): ReadonlyState<
    | {
        ref: Ref;
        transformer: string;
        params: object;
        status: 'ok' | 'pending' | 'error';
        error?: string;
        children: readonly Ref[];
        collapsed: boolean;
      }
    | undefined
  >;
}

/** `plugin.models.volumes`: each map with its statistics and histogram. */
export type VolumesModel = ReadonlyState<
  readonly {
    ref: Ref;
    label: string;
    stats: { min: number; max: number; mean: number; sigma: number };
    histogram: readonly number[];
    representations: readonly Ref[];
  }[]
>;

/** A target of a particle list: what stands for its particles (the scene-model design, Particle lists). */
export interface ParticleTargetInfo {
  /** The format's target id. */
  id: number;
  /** The entity or file name it was matched by. */
  name: string;
  /** Where it is read from: the format's own, a file, an entry id or a URL. */
  source: { kind: 'format' | 'file' | 'pdb' | 'url'; label: string };
  state: 'none' | 'loading' | 'ok' | 'failed';
  error?: StructIssue;
  /** 'structure', 'sites', 'volume', 'shape', 'particles' (a nested list). */
  kind?: string;
}

/** `plugin.models.particles`: each list with its facts, targets, representations, frame and tiles. */
export type ParticlesModel = ReadonlyState<
  readonly {
    ref: Ref;
    label: string;
    /** The format's id ('star', 'tbl', 'ndjson', 'em', 'simularium', 'mmcif', 'mspk'). */
    format: string;
    /** In the shown frame. */
    count: number;
    orientations: boolean;
    fibers: number;
    entities: number;
    compartments: number;
    attributes: readonly { column: string; label: string; min: number; max: number }[];
    cell?: { size: readonly [number, number, number] };
    targets: readonly ParticleTargetInfo[];
    representations: readonly Ref[];
    /** Absent for a list without frames. */
    frames?: { index: number; count: number; playing: boolean };
    /** Absent for a list loaded whole. */
    tiles?: { total: number; inView: number; loaded: number; drawn: number };
  }[]
>;
