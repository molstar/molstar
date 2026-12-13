/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Expansion's issues (_spec/definitions.md "Expansion", Severities): past a bound or on a cycle an error, and no
// derived tree; every other a warning that keeps it.

import { defineIssues } from '../tree/index.js';

export const DefIssues = defineIssues('repr.def', {
  'repr.def.nesting': {
    severity: 'error',
    description: 'Uses nest past the bound on nested uses (maxNesting): no derived tree',
    hint: 'Flatten the definitions, or raise maxNesting for this call',
  },
  'repr.def.nodes': {
    severity: 'error',
    description:
      'The derived tree places more values (nodes, list items, record fields) than the bound (maxNodes): no derived tree',
    hint: 'Per-copy data belongs in columns, not in uses; or raise maxNodes for this call',
  },
  'repr.def.depth': {
    severity: 'error',
    description: 'The derived tree is deeper than a reader reads (MaxDepth): no derived tree',
  },
  'repr.def.cycle': {
    severity: 'error',
    description: 'A definition reaches itself through its uses: no derived tree',
    hint: 'Break the cycle: a definition never uses itself, directly or through others',
  },
  'repr.def.unresolved': {
    severity: 'warning',
    description:
      "A use's definition cannot be read (found nowhere, no body root, or its address not one a use may name there): the use is kept as written",
    hint: 'Give the def resolver of the library that holds it, or name the def by a plain address of one node (from the root inside a body)',
  },
  'repr.def.set': {
    severity: 'warning',
    description: "An op of a use's overrides names a node gone from the instance, or one it may not: the op is skipped",
  },
  'repr.def.ref': {
    severity: 'warning',
    description: 'A ref inside an instance names no node, or leaves the instance: kept as written',
  },
});

export type DefCode = keyof typeof DefIssues.codes;
