/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @molstar/core/repr/schema: languages as data (kinds, parents, typed params including columns and tables, defaults,
// docs), validation with every issue, normalization on read, and what is generated from a description
// (_spec/schema.md).

export {
  type CheckLanguageOptions,
  checkLanguage,
  defineLanguage,
  type LanguageCode,
  LanguageIssues,
} from './check.js';
export type {
  Changes,
  ChildPlace,
  ColumnRows,
  ParamChange,
  RemarkChange,
  Reordered,
  RowSet,
  Where,
} from './changes.js';
export type { DefinitionKeys, DefinitionsSpec, DefResolver, ResolvedDef } from './definitions.js';
export { languageToMarkdown, signature, withDefaults } from './docs.js';
export {
  type ArgSpec,
  type ColumnSpec,
  type ColumnValue,
  type DataSpec,
  dataFormsOf,
  type Fields,
  idIsHeadOf,
  type KindSpec,
  type Language,
  type ParamSpec,
  type ParamsOf,
  type ParamType,
  type ParamValue,
  type ParamValues,
  type RefType,
  type TableSpec,
  type UnitsHook,
} from './language.js';
export {
  type NormalizeOptions,
  normalize,
  normalizeValue,
  validateAndNormalize,
} from './normalize.js';
export { unionNodeMember, type ValidateOptions } from './checker.js';
export type {
  InsertOp,
  MoveOp,
  Op,
  Place,
  RemarkOp,
  RemoveOp,
  ReplaceOp,
  SetOp,
  SetRowsOp,
  UnsetOp,
} from './ops.js';
export { SchemaIssues } from './issues.js';
export { quoted, refHint, typeName } from './type-names.js';
export { exposedResolver, type ExposedTarget } from './uses.js';
export { validate, validateValue } from './validate.js';
export { validateChanges } from './validate-changes.js';
