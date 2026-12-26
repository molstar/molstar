/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a tree's selectors say that is not one (`load.md §1`, Selectors): an unknown field, which the codec lets pass and
// the query would leave out, so that `{ chain: 'A' }` would be everything; and a selector that finds no atom.

import {
  type QueryTurns,
  type QueryWork,
  type Structure,
  type StructureQuery,
  TooMuchWork,
} from '@molstar/model/model/structure';
import { compile } from '@molstar/model/script/runtime/query/compiler';
import { trustPatterns } from '@molstar/struct-query-language/language/regex';
import { PatternRefused } from '@molstar/core/util/pattern';
import { nearest } from '@molstar/core/util/nearest';
import type { Field } from '@molstar/mvs-builder/tree/generic/field-schema';
import type { ParamsSchema } from '@molstar/mvs-builder/tree/generic/params-schema';
import type { Tree } from '@molstar/mvs-builder/tree/generic/tree-schema';
import { MVSTreeSchema } from '@molstar/mvs-builder/tree/mvs/mvs-tree';
import { ComponentExpressionFields, PrimitivePositionFields } from '@molstar/mvs-builder/tree/mvs/param-types';
import { substructureInParts } from './components/selector.js';
import { componentPropsFromSelector } from './load-helpers.js';

/** A selector with a field that there is not, or a query that is not run: it selects nothing. */
export interface SelectorIssue {
  /** The kind of its node, and which param: `component`, `label.position`. */
  readonly at: string;
  readonly fields: readonly string[];
  /** The selector as it would be written, without what is like no field. */
  readonly write?: string;
  /** Fields like none there is: to take out. */
  readonly extra: readonly string[];
  /** It looks like a place in the author's words (a pick's `at`), not like a slip in one name. */
  readonly isPlace: boolean;
  /** Why its query is not run. */
  readonly refused?: string;
}

/** An issue in one line. */
export function selectorIssueText({ at, fields, write, extra, refused }: SelectorIssue): string {
  if (refused) return `${at} selects nothing: ${refused}`;
  const named = (names: readonly string[]) => names.map((f) => `'${f.slice(0, 40)}'`).join(', ');
  const out = extra.length ? `; take out ${named(extra)}` : '';
  const right = write ? `${out ? ':' : ';'} write ${write}` : `; it has ${[...RowFields].slice(0, 8).join(', ')}, …`;
  return `${at} has no ${named(fields)}, so it selects nothing${out}${right}`;
}

type Row = Readonly<Record<string, unknown>>;
type Node = { kind: string; params?: Row; children?: Node[] } & object;

// (the range's insertion codes are the query's own, beside MolViewSpec's)
const RowFields = new Set<string>([...ComponentExpressionFields, 'beg_auth_ins_code', 'end_auth_ins_code']);
const PositionFields = new Set<string>([...RowFields, ...PrimitivePositionFields]);

/** Other names for the fields: a place's (`Place`), a PDB file's, a PyMOL selection's. */
const Others: Readonly<Record<string, string>> = {
  chain: 'auth_asym_id',
  chain_id: 'auth_asym_id',
  residue: 'auth_seq_id',
  resi: 'auth_seq_id',
  residue_number: 'auth_seq_id',
  insertion: 'pdbx_PDB_ins_code',
  name: 'label_comp_id',
  resn: 'label_comp_id',
  residue_name: 'label_comp_id',
  atom: 'label_atom_id',
  atom_name: 'label_atom_id',
  copy: 'instance_id',
  element: 'type_symbol',
  entity: 'label_entity_id',
};
/** What a place says that a selector does not: it is inside its structure. */
const PlaceFields = new Set(['chain', 'residue', 'residues', 'insertion', 'name', 'atom', 'copy', 'structure', 'alt']);

/** `row` in the names there are, and what is like none of them. */
function rewritten(row: Row): { write?: string; extra: string[] } {
  const extra: string[] = [];
  const out: Record<string, unknown> = {};
  for (const [k, v] of Object.entries(row)) {
    if (v === undefined || k === 'structure') continue;
    if (k === 'residues' && Array.isArray(v) && v.length === 2) {
      [out.beg_auth_seq_id, out.end_auth_seq_id] = v;
      continue;
    }
    const known = RowFields.has(k) ? k : Object.hasOwn(Others, k) ? Others[k] : nearest(k, [...RowFields]);
    if (known && (typeof v !== 'object' || v === null)) out[known] = v;
    else extra.push(k);
  }
  const said = Object.entries(out).map(([k, v]) => `${k}: ${typeof v === 'string' ? `'${v.slice(0, 40)}'` : v}`);
  return { extra, ...(said.length ? { write: `{ ${said.join(', ')} }` } : {}) };
}

const isRow = (v: unknown): v is Row => typeof v === 'object' && v !== null && !Array.isArray(v) && !('molql' in v);
/** The fields of `row` that there are not; those with no value say nothing. */
const unknownIn = (row: Row, known: ReadonlySet<string>) =>
  Object.keys(row).filter((k) => row[k] !== undefined && !known.has(k));

const fieldsOf = (schema: ParamsSchema, params: Row): Readonly<Record<string, Field>> =>
  schema.type === 'simple' ? schema.fields : (schema.cases[params[schema.discriminator] as string]?.fields ?? {});

/**
 * `root` with every such selector selecting nothing: a selector's row left out (of a list, the others stay), a primitive
 * at such a position left out whole. So does one whose query has a pattern that is not taken (`PatternRefused`); a
 * page's own document (`isOwn`) has its patterns run as code's are. The same object where there is none, so what is kept
 * by a node's identity stays.
 */
export function checkSelectors<T extends Tree>(
  root: T,
  isOwn = false,
  work?: QueryWork,
): { readonly root: T; readonly issues: SelectorIssue[] } {
  const issues: SelectorIssue[] = [];
  const isWrong = (row: unknown, known: ReadonlySet<string>, at: string): boolean => {
    const molql = (row as { molql?: unknown } | null | undefined)?.molql;
    if (molql && isOwn) trustPatterns(molql);
    const refused = molql ? refusedPattern(molql, work) : undefined;
    if (refused) {
      if (!issues.some((i) => i.at === at && i.refused === refused))
        issues.push({ at, fields: [], extra: [], isPlace: false, refused });
      return true;
    }
    if (!isRow(row)) return false;
    const fields = unknownIn(row, known);
    if (!fields.length) return false;
    const { write, extra } = rewritten(row);
    const isPlace = fields.every((f) => PlaceFields.has(f));
    if (!issues.some((i) => i.at === at && i.write === write && i.fields.join() === fields.join()))
      issues.push({ at, fields, extra, ...(write ? { write } : {}), isPlace });
    return true;
  };
  const visit = (node: Node): Node | undefined => {
    const { kind, children } = node;
    const params = node.params ?? {};
    let next = node;
    const { selector } = params;
    if (kind === 'primitive') {
      const fields = fieldsOf(MVSTreeSchema.nodes.primitive.params, params);
      for (const key of Object.keys(fields)) {
        const position = params[key];
        if (typeof position !== 'object' || position === null || !takesPositions(fields[key])) continue;
        const at = `${params.kind}.${key}`;
        const { expressions } = position as Row;
        const rows = Array.isArray(expressions) ? expressions : [];
        if (isWrong(position, PositionFields, at) || rows.some((r) => isWrong(r, RowFields, at))) return undefined;
      }
    } else if (Array.isArray(selector)) {
      const rows = selector.filter((r) => !isWrong(r, RowFields, `${kind}.selector`));
      if (rows.length < selector.length) next = { ...node, params: { ...params, selector: rows } };
    } else if (isWrong(selector, RowFields, `${kind}.selector`))
      next = { ...node, params: { ...params, selector: [] } };
    if (!children?.length) return next;
    let isSame = true;
    const kept: Node[] = [];
    for (const child of children) {
      const c = visit(child);
      if (c !== child) isSame = false;
      if (c) kept.push(c);
    }
    return isSame ? next : { ...next, children: kept };
  };
  return { root: visit(root as unknown as Node) as unknown as T, issues };
}

/**
 * Why a query is not run for its patterns; any other mistake is the validation's to say, and too much of them the cell's,
 * which fails and may be tried again.
 */
function refusedPattern(molql: unknown, work: QueryWork | undefined): string | undefined {
  try {
    compile(molql as never, work);
  } catch (e) {
    if (e instanceof PatternRefused) return e.message;
  }
  return undefined;
}

const Positions = new WeakMap<Field, boolean>();
/** Whether a primitive's param is a position (told by its codec's name, whose union lists what it takes). */
function takesPositions(field: Field): boolean {
  let is = Positions.get(field);
  if (is === undefined) Positions.set(field, (is = field.type.name.includes('PrimitiveComponentExpression')));
  return is;
}

/** The kinds whose selector is looked for: a component's, and those that color a part of a picture. */
const Selecting = new Set(['component', 'color', 'color_from_uri', 'color_from_source']);
/** A structure larger than this is not asked again (its component has been, once). */
const MaxAsked = 500_000;
const Asked = new WeakMap<Structure, Map<string, boolean>>();

function* isNothing(
  structure: Structure,
  selector: unknown,
  work: QueryWork,
  turns: QueryTurns | undefined,
): StructureQuery.Parts<boolean> {
  let of = Asked.get(structure);
  if (!of) Asked.set(structure, (of = new Map()));
  const key = JSON.stringify(selector);
  let is = of.get(key);
  if (is === undefined) {
    const props = componentPropsFromSelector(selector as never);
    is = !(yield* substructureInParts(structure, props, turns, work)).elementCount;
    of.set(key, is);
  }
  return is;
}

/** The selectors of `tree` that find no atom in the structure they are in, as written; asking them is `work`. */
export function* emptySelectors(
  tree: object,
  structureOf: (node: object) => Structure | undefined,
  work: QueryWork,
  turns?: QueryTurns,
): StructureQuery.Parts<string[]> {
  const out = new Set<string>();
  function* visit(node: Node, above: Structure | undefined): Generator<void, void, void> {
    const structure = node.kind === 'structure' ? structureOf(node) : above;
    const selector = node.params?.selector;
    // (`[]` is one that an issue was said of)
    const isAsked = selector !== undefined && selector !== 'all' && !(Array.isArray(selector) && !selector.length);
    if (structure && isAsked && Selecting.has(node.kind) && structure.elementCount <= MaxAsked) {
      let isEmpty = false;
      try {
        // (a component that is there has atoms)
        const made = node.kind === 'component' ? structureOf(node) : undefined;
        isEmpty = !made?.elementCount && (yield* isNothing(structure, selector, work, turns));
      } catch (e) {
        // (one that is too much is said by the node it is of)
        if (!(e instanceof TooMuchWork)) throw e;
      }
      if (isEmpty) out.add(`${node.kind.split('_')[0]}: ${shortOf(selector)}`);
    }
    for (const c of node.children ?? []) yield* visit(c, structure);
  }
  yield* visit(tree as Node, undefined);
  return [...out];
}

function shortOf(selector: unknown): string {
  if (typeof selector === 'string') return `'${selector}'`;
  if (isRow(selector)) return (rewritten(selector).write ?? '{ … }').slice(0, 160);
  return Array.isArray(selector) ? `[${selector.length} rows]` : '{ molql: … }';
}
