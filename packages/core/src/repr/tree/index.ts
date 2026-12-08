/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @molstar/core/repr/tree: the node and its values (typed columns among them), identity (the Merkle hash, equality),
// the spelling of atoms, addresses with query segments and the form-resolver table, and the coded issue
// (_spec/README.md). Codec-independent: the codecs are `repr/codecs/*`.

export {
  type Address,
  type AddressPattern,
  address,
  addressWordEnd,
  exactAddress,
  formEnd,
  isCanonicalAddress,
  isExactAddress,
  OperatorKinds,
  parseAddress,
  parseAddressIn,
  printAddress,
  printAddressAtom,
  type Segment,
} from './address.js';
export {
  type AtomsDialect,
  Delimiter,
  isBareString,
  KeywordPattern,
  printAtom,
  printKey,
  readQuoted,
  readWord,
  WordPattern,
} from './atoms.js';
export {
  CategoryColumn,
  type Column,
  type ColumnType,
  ColumnTypes,
  categoryColumn,
  canonicalColumn,
  categoryFromCodes,
  columnConstructor,
  columnMisfit,
  columnsEqual,
  columnType,
  columnValues,
  hashColumn,
  integerRange,
  isColumn,
  isFloatType,
  type NumericColumn,
  type NumericColumnType,
  toColumn,
} from './column.js';
export { hashBytes, hashNode, nodesEqual, valuesEqual } from './hash.js';
export {
  defineIssues,
  hasErrors,
  type Issue,
  type IssueCatalog,
  type IssueCodeInfo,
  type IssuePlace,
  issueOf,
  pathToPointer,
  type Severity,
  TreeIssues,
  type TreePath,
} from './issues.js';
export {
  type Atom,
  assertKeys,
  assertPrintable,
  IdHint,
  IdPattern,
  isNode,
  isRecord,
  isReservedKey,
  KindHint,
  KindPattern,
  kindNamespace,
  MaxDepth,
  type Node,
  own,
  type Params,
  type Value,
  type ValueRecord,
  visitTree,
} from './node.js';
export {
  addressOf,
  CancelEvery,
  type FormResolver,
  type FormResolverInput,
  type FormResolverResult,
  matchesAddress,
  matchesForm,
  type Named,
  resolveAddress,
  type Selected,
  type Selection,
  type SelectOptions,
  selectAddress,
  unknownFormKey,
} from './select.js';
export {
  type AddressAtom,
  type Bytes,
  bytes,
  isAddressAtom,
  isBytes,
  isQuantity,
  isSym,
  type Quantity,
  quantity,
  type Sym,
  sym,
} from './values.js';
