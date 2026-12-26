/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The scene model's public shapes (plugin › Scene): the nodes derived from the engine's state tree, their facts, the
// kind registry, components as targets, the custom-property lifecycle. Plain data: nothing here holds the engine.

import type { ReadonlyState } from '@molstar/core/reactive';
import type { AssetManager } from '@molstar/core/util/assets';

/** A scene node's id: the engine cell's ref. */
export type Ref = string;

/** A report tied to a node (plugin › Reporting). */
export interface SceneIssue {
  readonly code: `struct.${string}`;
  readonly severity: 'info' | 'warning' | 'error';
  readonly message: string;
  readonly hint?: string;
  readonly source?: string;
}

export type SceneNodeKind =
  | 'structure'
  | 'component'
  | 'representation'
  | 'volume'
  | 'volume-representation'
  /** Streamed density: its structure's node (Other) and a channel's under it (the volume feature's kinds). */
  | 'density'
  | 'density-channel'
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
  | 'residue'
  | `ext:${string}`;

/** A node of the scene: a structure, component, representation, volume, …, or an extension's kind. */
export interface SceneNode {
  /** The cell's ref: stable across saves, opens and switches. A lazy group's row: `<structure>/<group>/<key>`. */
  readonly id: Ref;
  readonly kind: SceneNodeKind;
  /** The scene parent (hidden cells are skipped). */
  readonly parent?: Ref;
  /** Its group under a structure ('components', 'other', 'entities'), from its kind. */
  readonly group?: string;
  /** The plain label; a collision suffix is the view's (`sceneDisplayLabels`). */
  readonly label: string;
  /** 'preset:<id>', an MVS node's ref, an extension's. */
  readonly tags: readonly string[];
  /** The cell's own eye (plugin › Scene › Visibility); of an Entities row: none of its atoms is hidden. */
  readonly visible: boolean;
  /** An Entities row with some of its atoms hidden. */
  readonly partly?: ScenePart;
  readonly state: 'ok' | 'pending' | 'error';
  readonly error?: SceneIssue;
  /** A row whose data comes from a service. */
  readonly fetch?: { readonly state: 'fetching' | 'failed'; readonly label: string };
  /** The command that opens its view. */
  readonly opens?: string;
  /** The command that edits its params by `{ ref, path, value }` (its kind's: the inspector's full form). */
  readonly update?: string;
  /** Moves each time the node's derivation changes: caches key on it. */
  readonly version: number;
  /** The model ref the node is made from (a structure) or draws (a unit cell): what ties them (plugin › Structure). */
  readonly model?: Ref;
  /** Which model of its file a structure shows, from 1, where the file has several and it shows one. */
  readonly modelNumber?: number;
  /** A shape a Scene row owns (a structure's unit cell): shown by that row, never listed again as a root. */
  readonly owned?: true;
  /** A saccharide residue's SNFG symbol (an Entities row of a branched entity, plugin › Scene › Entities). */
  readonly saccharide?: SceneSaccharide;
}

/** How much of a row is not hidden: `shown` of its `atoms`. */
export interface ScenePart {
  readonly shown: number;
  readonly atoms: number;
}

/** SNFG's symbol shapes (the engine's carbohydrate constants by name; `flat-hexagon` is SNFG's unknown). */
export type SnfgShape =
  | 'sphere'
  | 'cube'
  | 'crossed-cube'
  | 'divided-diamond'
  | 'cone'
  | 'divided-cone'
  | 'flat-box'
  | 'star'
  | 'diamond'
  | 'flat-diamond'
  | 'flat-hexagon'
  | 'pentagon';

/** A saccharide's SNFG symbol: its shape, its colors (`#rrggbb`; a divided shape's second half second), its names. */
export interface SceneSaccharide {
  readonly shape: SnfgShape;
  readonly colors: readonly string[];
  /** SNFG's abbreviation (`Man`, `GlcNAc`; `Unk` unknown). */
  readonly abbr: string;
  /** Its name and component (`β-D-mannose (MAN)`): the row's tooltip. */
  readonly name: string;
}

/** Counts and kinds of a structure, computed lazily and cached by version (plugin › Scene › Facts). */
export interface SceneFacts {
  readonly atoms: number;
  readonly residues: number;
  /** `id` and `label` as the file has them: data, not words. */
  readonly chains: readonly { readonly id: string; readonly label: string; readonly entity: string }[];
  readonly entities: readonly { readonly id: string; readonly label: string; readonly kind: string }[];
  readonly ligands: readonly { readonly name: string; readonly label: string; readonly count: number }[];
  readonly models: number;
  /** The crystal cell's space group, when the structure has one (what a unit cell row is offered by). */
  readonly spaceGroup?: string;
  /** The structure is a PDB entry's (one model with a PDB id: what an archive's services answer for), when it is. */
  readonly pdbEntry?: true;
  /** The structure's file says it has a density map, or may have one (a map server can be asked for it). */
  readonly densityMap?: true;
  /** The file lists assemblies (mmCIF `pdbx_struct_assembly`), or the model is integrative: what an assembly service covers. */
  readonly assemblies?: true;
  /**
   * The longest entity sequence of each polymer kind, in residues, when the structure has a polymer: a membrane is
   * placed around protein chains of 15 residues or more (an extension's row offered by it).
   */
  readonly polymerLengths?: { readonly protein: number; readonly nucleic: number };
  /** The first model's mmCIF categories, when it has any: an annotation the file carries (an extension's section's `when`). */
  readonly categories?: readonly string[];
}

export interface SceneGroupState {
  readonly state: 'idle' | 'pending' | 'ready';
  readonly count?: number;
}

/** The rule that chose the current structures (F-STRUCT-8). */
export type CurrentRule = 'named' | 'focused' | 'selection' | 'visible';

/** `plugin.models.scene`. */
export interface SceneModel {
  /** Structures (by trajectory), volumes, shapes, particles, measurements. */
  readonly roots: ReadonlyState<readonly SceneNode[]>;
  /** A node, by id. As `children`, `facts` and `group`: one state for the same question while the node is there. */
  node(id: Ref): ReadonlyState<SceneNode | undefined>;
  /** The children of a node; with `group`, that group's (a lazy group computed on first read). */
  children(id: Ref, group?: string): ReadonlyState<readonly SceneNode[]>;
  facts(id: Ref): ReadonlyState<SceneFacts | 'pending'>;
  /** A lazy group's state. */
  group(id: Ref, group: string): ReadonlyState<SceneGroupState>;
  /** The current structures (F-STRUCT-8, `config.scene.current.rule`). */
  readonly current: ReadonlyState<readonly Ref[]>;
  /** The kind registry. */
  readonly kinds: ReadonlyState<readonly SceneKind[]>;
}

/** A read-only view of an engine cell, as a kind matches it. */
export interface CellView {
  readonly ref: Ref;
  /** The transformer's id ('ms-plugin.structure-component', 'anvil:membrane'). */
  readonly transformer: string;
  readonly params: object;
  /** The tree parent. */
  readonly parent: Ref | undefined;
  /** The structure the cell hangs from, when it does (the nearest structure-kind ancestor, itself excluded). */
  readonly structureRef: Ref | undefined;
  /** The type of the cell's object ('Structure', 'Structure 3D'); empty while it has none. */
  readonly objectType: string;
  /** The object's label, or the transformer's name while it has none. */
  readonly objectLabel: string;
}

/** Which cells become which nodes (`StructFeature`'s kinds, an extension's scene row). */
export interface SceneKind {
  readonly kind: SceneNodeKind;
  match(cell: CellView): boolean;
  /** Where the node sits: a ref; `skip-to-parent`, the nearest ancestor that is a node; undefined, a root. */
  parent(cell: CellView): Ref | 'skip-to-parent' | undefined;
  label(cell: CellView): string;
  facts?(cell: CellView): SceneFacts;
  /** Under a structure: 'components', 'other', … */
  readonly group?: string;
  /** The command id that opens its view. */
  opens?(cell: CellView): string | undefined;
  /** The node's `model`: the cell's tree parent. */
  readonly model?: true;
  /** The node is a shape a Scene row owns (`SceneNode.owned`). */
  readonly owned?: true;
  /**
   * The command that edits a node's params by `{ ref, path, value }` (a path into the cell's params, a mapped `name`
   * starting its choice's defaults): the viewer's inspector draws the full form for it. An extension's kind gives its
   * own (plugin › Scene › Kinds).
   */
  readonly update?: string;
}

export type PropertyStatus =
  | { readonly state: 'absent' }
  | { readonly state: 'computing'; readonly progress?: number }
  | { readonly state: 'ready' }
  | { readonly state: 'failed'; readonly issue: SceneIssue };

/** `plugin.models.properties`: custom properties per structure, attached on demand (plugin › Properties). */
export interface PropertiesModel {
  status(structure: Ref, property: string): ReadonlyState<PropertyStatus>;
  /** Attaches it if absent; resolves when ready or failed. */
  /** `assets`: the run's own (`ctx.assets`), so a fetching provider is judged by the run's scope. */
  ensure(
    structure: Ref,
    property: string,
    options?: { signal?: AbortSignal; assets?: AssetManager },
  ): Promise<PropertyStatus>;
  cancel(structure: Ref, property: string): void;
}
