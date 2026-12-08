/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Where the S-expression printing puts a node's remarks (_spec/README.md "Codecs", Remarks): `head` before the node's
// form (printed by whoever prints the node), a key's before its keyword (a custom key's inside `:$custom`), an arg's
// before that positional value, `tail` before the closing bracket. One comment at an anchor prints as `;` lines; a
// second, a comment with data or without text, and any other remark print as `(@type "text" :key value …)`. An anchor
// the printing cannot show by place (a key unset, an arg gone, an arg that is itself a form: its head comes first)
// prints at the tail with `:$at` saying it, so a reader of remarks gives it back as written.

import { isNode, type Node, own, type Remark, type RemarkAnchor } from '../../tree/index.js';

/** Which remarks the printing shows: all (the default), comments only (a people's view), or none. */
export type PrintRemarks = boolean | 'comments';

/** The keyword of a remark form's explicit anchor: `(@comment "text" :$at (:key "a"))`. */
export const AtKey = '$at';

/** A remark as printed: a `;` run (`line`), or a form, with its anchor said (`explicit`). */
export interface Printed {
  readonly remark: Remark;
  readonly line: boolean;
  readonly explicit: boolean;
}

/** A node's remarks by where they print. */
export interface Placed {
  readonly head: Printed[];
  readonly tail: Printed[];
  readonly keys: Map<string, Printed[]>;
  readonly custom: Map<string, Printed[]>;
  readonly args: Map<number, Printed[]>;
}

/** Where each of a node's remarks prints, or undefined when it prints none. */
export function placeRemarks(node: Node, which: PrintRemarks): Placed | undefined {
  if (!which || !node.remarks?.length) return undefined;
  const placed: Placed = { head: [], tail: [], keys: new Map(), custom: new Map(), args: new Map() };
  const groups: [Printed[], Remark, boolean][] = [];
  for (const r of node.remarks) {
    if (which === 'comments' && r.type !== 'comment') continue;
    const [group, explicit] = groupOf(node, r.at, placed);
    groups.push([group, r, explicit]);
  }
  for (const [group, remark, explicit] of groups) {
    // the first plain comment at an anchor shown by place is a `;` run
    // a text a `;` line cannot carry (a carriage return) prints as a form
    const plain =
      remark.type === 'comment' &&
      remark.text !== undefined &&
      remark.data === undefined &&
      !remark.text.includes('\r');
    const line = plain && !explicit && !group.some((p) => p.line);
    group.push({ remark, line, explicit });
  }
  return placed;
}

function groupOf(node: Node, at: RemarkAnchor, placed: Placed): [Printed[], boolean] {
  if (at === 'head') return [placed.head, false];
  if (at === 'tail') return [placed.tail, false];
  if ('arg' in at) {
    const arg = node.args?.[at.arg];
    if (arg === undefined) return [placed.tail, true];
    return [list(placed.args, at.arg), isNode(arg)];
  }
  const record = at.where === 'custom' ? node.custom : node.params;
  if (!record || own(record, at.key) === undefined) return [placed.tail, true];
  return [list(at.where === 'custom' ? placed.custom : placed.keys, at.key), false];
}

function list<K>(map: Map<K, Printed[]>, key: K): Printed[] {
  let l = map.get(key);
  if (!l) map.set(key, (l = []));
  return l;
}

/** A comment's `;` lines, the later ones at `column`: `; text`, an empty line `;`. */
export function commentLines(text: string, column: number): string {
  return text
    .split('\n')
    .map((l) => (l ? `; ${l}` : ';'))
    .join(`\n${' '.repeat(column)}`);
}
