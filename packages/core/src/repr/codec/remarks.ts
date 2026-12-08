/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A node's `remarks` key as JSON and MessagePack spell it (_spec/README.md "Codecs"): a list of
// `{ type, text?, data?, at }`, `at` as `"head"`, `"tail"`, `{ "key": …, "where"?: … }` or `{ "arg": … }`. The entries
// are remarks by position, never nodes (`type`, not `kind`); a malformed one is `repr.tree.node.shape` at its path.

import {
  anchorMisfit,
  anchorOf,
  type Issue,
  issueOf,
  KindPattern,
  type Remark,
  type RemarkAnchor,
  TreeIssues,
  type TreePath,
  type ValueRecord,
} from '../tree/index.js';
import { isAtomObject } from '../tree/values.js';

const RemarkKeys = new Set(['type', 'text', 'data', 'at']);

/**
 * A plain object (as JSON.parse and the binary decoders make a map): never a class instance, so a codec's own values
 * (an atom object, a column, a decoder's marker for a tagged item) are no record.
 */
const isObject = (v: unknown): v is Record<string, unknown> => {
  if (typeof v !== 'object' || v === null || Array.isArray(v) || isAtomObject(v)) return false;
  const proto = Object.getPrototypeOf(v);
  return proto === Object.prototype || proto === null;
};

/** A remark as the plain value an encoder writes: its data by `data` (the encoder's record writer). */
export function remarkToPlain(r: Remark, data: (record: ValueRecord) => unknown): Record<string, unknown> {
  const out: Record<string, unknown> = { type: r.type };
  if (r.text !== undefined) out.text = r.text;
  if (r.data !== undefined) out.data = data(r.data);
  out.at = typeof r.at === 'string' ? r.at : { ...r.at };
  return out;
}

/**
 * A node's remarks from the decoded `remarks` key, or undefined (none, or issues pushed). `data` decodes a remark's
 * data record as the codec decodes a record (its tagged atoms and columns). `misfit`, when given, reports a data that
 * is no record in the codec's own terms (a malformed tag: `repr.tree.value.tag`) and says whether it did; else it is
 * `repr.tree.node.shape`.
 */
export function readRemarks(
  value: unknown,
  path: TreePath,
  issues: Issue[],
  data: (record: Record<string, unknown>, path: TreePath) => ValueRecord,
  misfit?: (value: unknown, path: TreePath) => boolean,
): Remark[] | undefined {
  const bad = (at: TreePath, message: string) =>
    issues.push(issueOf(TreeIssues, 'repr.tree.node.shape', message, { path: [...at], hint: RemarkHint }));
  if (!Array.isArray(value)) {
    bad(path, '`remarks` must be a list of remarks');
    return undefined;
  }
  const out: Remark[] = [];
  value.forEach((r, i) => {
    const at = [...path, i];
    if (!isObject(r) || Object.hasOwn(r, 'kind')) return bad(at, 'A remark is an object with a `type`, never a node');
    for (const key of Object.keys(r)) if (!RemarkKeys.has(key)) bad([...at, key], 'Not a remark key');
    const { type, text, data: d, at: anchor } = r;
    if (typeof type !== 'string' || !KindPattern.test(type)) return bad([...at, 'type'], 'A remark type is a word');
    if (text !== undefined && typeof text !== 'string') return bad([...at, 'text'], 'A remark text is a string');
    if (d !== undefined && (!isObject(d) || Object.hasOwn(d, 'kind'))) {
      if (misfit?.(d, [...at, 'data'])) return;
      return bad([...at, 'data'], 'A remark data is a record (an object without `kind`)');
    }
    if (anchorMisfit(anchor)) return bad([...at, 'at'], 'A remark anchor is head, tail, {key, where?} or {arg}');
    const remark: { -readonly [K in keyof Remark]: Remark[K] } = { type, at: anchorOf(anchor as RemarkAnchor) };
    if (text !== undefined) remark.text = text;
    if (d !== undefined) remark.data = data(d as Record<string, unknown>, [...at, 'data']);
    out.push(remark);
  });
  return out;
}

const RemarkHint = '{ type, text?, data?, at }, at "head", "tail", { key, where? } or { arg }';
