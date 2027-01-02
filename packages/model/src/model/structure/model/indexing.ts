/**
 * Copyright (c) 2018-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/** Index of an element in the model data */
export type ElementIndex = { readonly '@type': 'element-index' } & number;
/**
 * An atom's row among those of its model in the file, from 0 (`Model.getAtomRows`): by it a frame's coordinates and listed
 * bonds have their atoms. Its `ElementIndex` is another number where the file's atoms had to be sorted.
 */
export type AtomRow = { readonly '@type': 'atom-row' } & number;
/** Index of a residue in the model data */
export type ResidueIndex = { readonly '@type': 'residue-index' } & number;
/** Index of a chain in the model data */
export type ChainIndex = { readonly '@type': 'chain-index' } & number;
/** Index of an entity in the model data */
export type EntityIndex = { readonly '@type': 'entity-index' } & number;
