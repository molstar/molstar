/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The patches' conformance cases of address atoms (_spec/patches.md "Patches", The conformance suite), part of
// `PatchCases`: written with the suite's helpers, passed in (a type-only import back, so no import cycle).

import { address, type Node, type Value } from '../tree/index.js';
import type { PatchCase } from './conformance.js';
import type { ApplyOptions, Patch } from './patch.js';

type P = Node['params'];

/** The suite's helpers the atom cases are written with (`conformance.ts`). */
export interface CaseKit {
  readonly lang: ApplyOptions;
  readonly leaf: (id: string, params?: P) => Node;
  readonly box: (id: string, params: P | undefined, ...children: Node[]) => Node;
  readonly doc: (params: P | undefined, ...children: Node[]) => Node;
  readonly step: (ops: Patch['ops']) => Node;
  readonly no: (name: string, patch: Patch, codes: readonly string[], options?: ApplyOptions, root?: Node) => PatchCase;
}

/**
 * Address atoms anywhere (custom data, `any`, deep in records and lists), with and without a language: a move rewrites
 * them as atoms, the addresses nested in their forms with them; strings stay strings outside typed slots, and a stored
 * patch's `at` stays a string; the inverse restores what the move back would drag.
 */
export function atomCases({ lang, leaf, box, doc, step, no }: CaseKit): PatchCase[] {
  const at = address;
  const rename = (from: string, to: string) =>
    ({ op: 'move', at: [from], parent: [], place: { last: true }, rename: to }) as const;
  const tree = (a: string, extra: Value, custom: Value, link: Value = '/a/x') =>
    doc(
      undefined,
      box('b', undefined),
      { ...box('r', { link, extra }), custom: { see: custom } },
      box(a, undefined, leaf('x')),
    );
  const cases: PatchCase[] = [];
  for (const options of [undefined, lang]) {
    const w = options ? 'with a language' : 'without a language';
    cases.push(
      {
        name: `atoms in custom data and in an any param follow a move, ${w}`,
        root: tree('a', { deep: [1, at('/a/x')], text: '/a/x' }, at('/a')),
        patch: { ops: [rename('a', 'c')] },
        ...(options ? { options } : {}),
        expect: {
          ok: true,
          // a typed string ref follows only with a language
          root: tree('c', { deep: [1, at('/c/x')], text: '/a/x' }, at('/c'), options ? '/c/x' : '/a/x'),
          ...(options ? {} : { refs: 'rewritten' as const }),
          changes: {
            made: [],
            params: [
              {
                at: ['r'],
                keys: options ? ['extra', 'link'] : ['extra'],
                where: 'params',
                rewritten: options ? ['extra', 'link'] : ['extra'],
              },
              { at: ['r'], keys: ['see'], where: 'custom', rewritten: ['see'] },
            ],
            children: [[]],
            removed: [],
            moved: [{ from: ['a'], to: ['c'] }],
          },
          classes: [
            { class: 'relink', at: ['r'], keys: options ? ['extra', 'link'] : ['extra'], where: 'params' },
            { class: 'relink', at: ['r'], keys: ['see'], where: 'custom' },
            { class: 'rename', at: ['c'], was: ['a'] },
          ],
        },
      },
      {
        name: `an address nested in an atom's form is part of it: rewritten with it, ${w}`,
        root: tree('a', [at('/b/(near :of /a/x)')], at('/b/(near :of [/a /a/x])'), at('/b')),
        patch: { ops: [rename('a', 'c')] },
        ...(options ? { options } : {}),
        expect: {
          ok: true,
          root: tree('c', [at('/b/(near :of /c/x)')], at('/b/(near :of [/c /c/x])'), at('/b')),
        },
      },
      {
        name: `the inverse of a move never drags an atom the move did not rewrite, ${w}`,
        // /c/x in custom data dangles; the move makes it name a node, and the move back would take it along
        root: doc(undefined, { ...box('a', undefined), custom: { see: at('/c/x') } }, box('m', undefined, leaf('x'))),
        patch: { ops: [rename('m', 'c')] },
        options: { ...options, allowRebind: true },
        expect: {
          ok: true,
          root: doc(undefined, { ...box('a', undefined), custom: { see: at('/c/x') } }, box('c', undefined, leaf('x'))),
        },
      },
      {
        name: `a set atom follows a later move, and the inverse sets it back, ${w}`,
        root: doc(undefined, box('a', undefined, leaf('x')), box('b', undefined)),
        patch: {
          ops: [
            { op: 'set', at: ['b'], key: 'see', value: at('/a/x'), where: 'custom' },
            { op: 'set', at: ['b'], key: 'extra', value: { to: at('/a') } },
            rename('a', 'c'),
          ],
        },
        ...(options ? { options } : {}),
        expect: {
          ok: true,
          root: doc(
            undefined,
            { ...box('b', { extra: { to: at('/c') } }), custom: { see: at('/c/x') } },
            box('c', undefined, leaf('x')),
          ),
        },
      },
    );
  }
  // link integrity judges atoms anywhere, with and without a language
  for (const options of [undefined, lang]) {
    const w = options ? 'with a language' : 'without a language';
    const held = (see: Value, ...kids: Node[]) =>
      doc(undefined, { ...box('a', undefined), custom: { see } }, box('b', undefined, leaf('x')), ...kids);
    cases.push(
      no(
        `an atom in custom data left dangling refused, ${w}`,
        { ops: [{ op: 'remove', at: ['b', 'x'] }] },
        ['repr.patch.dangling'],
        options,
        held([at('/b/x')]),
      ),
      {
        name: `an atom in custom data left dangling allowed: its inverse needs a rebinding, ${w}`,
        root: held({ deep: at('/b/x') }),
        patch: { ops: [{ op: 'remove', at: ['b', 'x'] }] },
        options: { ...options, allowDangling: true },
        expect: {
          ok: true,
          root: doc(undefined, { ...box('a', undefined), custom: { see: { deep: at('/b/x') } } }, box('b', undefined)),
          codes: ['repr.patch.dangling'],
          inverseNeeds: { allowRebind: true },
        },
      },
      no(
        `an atom written dangling in custom data refused, ${w}`,
        { ops: [{ op: 'set', at: ['b'], key: 'see', value: at('/nowhere'), where: 'custom' }] },
        ['repr.patch.dangling'],
        options,
        held(at('/b')),
      ),
      no(
        `an atom in an any param rebound by an insert refused, ${w}`,
        { ops: [{ op: 'insert', parent: [], place: { last: true }, node: box('z', undefined) }] },
        ['repr.patch.rebound'],
        options,
        doc(undefined, box('a', { extra: [at('/z')] })),
      ),
      {
        name: `an atom in custom data rebound by an insert allowed: its inverse needs both, ${w}`,
        root: held(at('/z')),
        patch: { ops: [{ op: 'insert', parent: [], place: { last: true }, node: box('z', undefined) }] },
        options: { ...options, allowRebind: true },
        expect: { ok: true, inverseNeeds: { allowRebind: true, allowDangling: true } },
      },
      {
        name: `a remove of content holding an atom that already dangled: its inverse needs nothing more, ${w}`,
        root: doc(undefined, { ...box('a', undefined), custom: { see: at('/zz') } }),
        patch: { ops: [{ op: 'remove', at: ['a'] }] },
        ...(options ? { options } : {}),
        expect: { ok: true, root: doc(undefined), codes: [] },
      },
    );
  }
  // a node's args have no key an op sets: the inverse's move back would drag an atom there, so it replaces the node
  cases.push({
    name: "an atom in an addressed node's args the inverse's move would drag: set back by a replace of the node",
    root: doc(undefined, box('a', undefined, leaf('x')), box('b', undefined, leaf('x')), {
      kind: 'data',
      id: 'n',
      args: [at('/b/x')],
    }),
    patch: { ops: [{ op: 'remove', at: ['b'] }, rename('a', 'b')] },
    options: { allowDangling: true, allowRebind: true },
    expect: { ok: true, refs: 'not-rewritten' },
  });
  // a stored patch's `at` and `parent` stay strings, its set value an atom, by their own rules
  cases.push({
    name: "a stored patch's at and parent stay strings; an atom it sets in custom data follows as an atom",
    root: doc(
      undefined,
      box('a', undefined, leaf('x')),
      box('s', {
        step: step([
          { op: 'set', at: ['a', 'x'], key: 'see', value: at('/a/x'), where: 'custom' },
          { op: 'move', at: ['a', 'x'], parent: ['a'], place: { after: null } },
        ]),
      }),
    ),
    patch: { ops: [rename('a', 'c')] },
    options: lang,
    expect: {
      ok: true,
      root: doc(
        undefined,
        box('s', {
          step: step([
            { op: 'set', at: ['c', 'x'], key: 'see', value: at('/c/x'), where: 'custom' },
            { op: 'move', at: ['c', 'x'], parent: ['c'], place: { after: null } },
          ]),
        }),
        box('c', undefined, leaf('x')),
      ),
    },
  });
  return cases;
}
