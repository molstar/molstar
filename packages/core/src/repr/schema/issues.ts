/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The issues validation reports (_spec/schema.md "Validation", "Definitions"): every code, with its severity and what
// it means.

import { defineIssues } from '../tree/index.js';

export const SchemaIssues = defineIssues('repr.schema', {
  'repr.schema.root.kind': { severity: 'error', description: "The root is not the language's root kind" },
  'repr.schema.kind.unknown': { severity: 'error', description: 'A kind the language does not have' },
  'repr.schema.kind.extension': {
    severity: 'warning',
    description: "A kind in a namespace the language does not have (an extension's): kept and skipped, not checked",
    hint: 'register the extension that defines it',
  },
  'repr.schema.parent.invalid': { severity: 'error', description: 'A node sits under a kind it may not sit under' },
  'repr.schema.id.missing': { severity: 'error', description: 'A node of a kind that needs an id has none' },
  'repr.schema.id.forbidden': { severity: 'error', description: 'A node of a kind that takes no id has one' },
  'repr.schema.id.duplicate': { severity: 'error', description: 'Two sibling nodes have the same id' },
  'repr.schema.param.unknown': { severity: 'error', description: 'A param (or record field) the kind does not have' },
  'repr.schema.param.missing': { severity: 'error', description: 'A required param (or record field) is absent' },
  'repr.schema.param.type': { severity: 'error', description: 'A value is not of its param type' },
  'repr.schema.param.enum': { severity: 'error', description: 'A string is not one of the values its param allows' },
  'repr.schema.param.pattern': { severity: 'error', description: 'A string does not match its param pattern' },
  'repr.schema.param.range': {
    severity: 'error',
    description: 'A number, or the length of a list or column, is outside its range',
  },
  'repr.schema.param.unit': {
    severity: 'error',
    description: "A quantity the units hook does not read in its slot's unit, or a quantity where a pure number is",
  },
  'repr.schema.column.type': {
    severity: 'error',
    description:
      'A column value is not of its declared element type: a typed array of another, or an item that does not fit',
  },
  'repr.schema.table.length': { severity: 'error', description: "A table's columns are not of equal length" },
  'repr.schema.table.column': {
    severity: 'error',
    description: "A table's extra column is neither a column nor a list",
  },
  'repr.schema.table.key': { severity: 'error', description: "A table's key column holds a value twice" },
  'repr.schema.slot.language': { severity: 'error', description: 'A slot names a language that is not registered' },
  'repr.schema.slot.kind': { severity: 'error', description: 'A slot holds a node of a kind it does not allow' },
  'repr.schema.ref.address': {
    severity: 'error',
    description: 'A reference is not an address (/a/b), or not a bare id where its slot resolves ids (:in)',
  },
  'repr.schema.args.count': {
    severity: 'error',
    description: "A data form holds fewer or more positional values than its kind's",
  },
  'repr.schema.args.shape': {
    severity: 'error',
    description: 'A data form has an id or children, or a node of another kind has args',
  },
  'repr.schema.def.parameter': {
    severity: 'error',
    description:
      "A definition's parameter is not a param type as data (a type, its fields, required or a default), or not an id",
  },
  'repr.schema.def.default': { severity: 'error', description: "A parameter's default is not of its type" },
  'repr.schema.def.body': {
    severity: 'error',
    description: 'A definition holds no body root, more than one, or one without an id',
    hint: 'one child, with an id: the body root',
  },
  'repr.schema.def.cycle': { severity: 'error', description: 'A use reaches its own definition again' },
  'repr.schema.def.nesting': {
    severity: 'error',
    description: "Uses nest past the language's bound (maxNesting)",
  },
  'repr.schema.def.nodes': {
    severity: 'error',
    description:
      "A def's or a use's instance places more values (nodes, list items, record fields) than the language's bound (maxNodes): never a truncation",
  },
  'repr.schema.def.unresolved': {
    severity: 'warning',
    description:
      "A use's definition is found nowhere: neither in the tree nor by the resolver; its uses are not checked",
    hint: 'give the definition, or a resolver that finds it',
  },
  'repr.schema.def.hole_type': {
    severity: 'error',
    description: "A hole's parameter has a type whose values do not all fit the slot it is written in",
  },
  'repr.schema.def.hole_unknown': { severity: 'error', description: 'A hole names no parameter of its definition' },
  'repr.schema.def.hole_outside': { severity: 'error', description: "A hole outside a definition's body" },
  'repr.schema.def.arg_missing': { severity: 'error', description: 'A use lacks an argument its definition requires' },
  'repr.schema.def.arg_unknown': { severity: 'error', description: 'A use names an argument its definition lacks' },
  'repr.schema.def.outward': {
    severity: 'error',
    description:
      "A relative address inside a body leaves its root, or a body's use names its definition or a ref argument by one",
    hint: 'an address from the root (/a/b): it names the same node from every instance',
  },
  'repr.schema.def.surface': {
    severity: 'error',
    description:
      "An override or a ref names a node of an instance off its surface (the root's children and the names its definition exposes)",
    hint: 'expose the node by name in the definition (exposes), and name it by its exposed step',
  },
  'repr.schema.limit_exceeded': {
    severity: 'warning',
    description: 'More issues than asked for: the rest are not reported',
  },
});
export type Code = keyof typeof SchemaIssues.codes;
