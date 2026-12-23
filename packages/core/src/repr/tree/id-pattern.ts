/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a node's id is (_spec/README.md), apart from the tree: what checks or writes ids alone brings no node.

/**
 * An id is local: unique among its siblings, and a node's address is the path of ids from the root (address.ts). So an
 * id is one address segment: letters, digits, `_`, `.`, `+`, `-`, opening with a letter, a digit or `_` (no separator,
 * no empty segment, nothing an address would have to quote).
 */
export const IdPattern = /^[\p{L}\p{N}_][\p{L}\p{N}_.+-]*$/u;
export const IdHint = 'a letter, digit or _, then letters, digits, _, ., + or -';
