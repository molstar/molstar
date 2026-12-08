/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The patches' conformance cases of relative refs (_spec/patches.md "Patches", Refs follow a move or a rename), part of
// `PatchCases`: a relative ref names a node from its holder; one whose holder and target move together is unchanged,
// one whose holder or target moves apart is rewritten from the holder's place to the target's, kept relative; link
// integrity reads it through its resolution. Each with and without a language; the expected refs are written by hand.

import { address, type Node, type Value } from '../tree/index.js';
import type { CaseKit } from './conformance-atoms.js';
import type { PatchCase } from './conformance.js';
import type { Op } from './patch.js';

export function relativeCases({ lang, leaf, box, doc, step, no }: CaseKit): PatchCase[] {
  const at = address;
  const move = (from: string[], parent: string[], rename?: string): Op => ({
    op: 'move',
    at: from,
    parent,
    place: { last: true },
    ...(rename ? { rename } : {}),
  });
  /** `/r` holding `link` (and the same ref in custom data), `/t/x` a target, `/d` an empty box. */
  const tree = (link: string, ...order: ('r' | 't' | 'd')[]) => {
    const parts = {
      r: { ...box('r', { link: at(link) }, leaf('y')), custom: { see: at(link) as Value } },
      t: box('t', undefined, leaf('x')),
      d: box('d', undefined),
    };
    return doc(undefined, ...(order.length ? order : (['r', 't', 'd'] as const)).map((k) => parts[k]));
  };
  const held = (r: Node, link: string): Node => ({ ...r, params: { link: at(link) }, custom: { see: at(link) } });
  const cases: PatchCase[] = [];
  for (const options of [undefined, lang]) {
    const w = options ? 'with a language' : 'without a language';
    const o = options ? { options } : {};
    const rewritten = options ? {} : { refs: 'rewritten' as const };
    const notRewritten = options ? {} : { refs: 'not-rewritten' as const };
    cases.push(
      {
        name: `a relative ref whose holder and target move together is unchanged, ${w}`,
        root: doc(
          undefined,
          box('g', undefined, held(box('r', undefined, leaf('y')), '../t/x'), box('t', undefined, leaf('x'))),
          box('d', undefined),
        ),
        patch: { ops: [move(['g'], ['d'])] },
        ...o,
        expect: {
          ok: true,
          root: doc(
            undefined,
            box(
              'd',
              undefined,
              box('g', undefined, held(box('r', undefined, leaf('y')), '../t/x'), box('t', undefined, leaf('x'))),
            ),
          ),
          codes: [],
          ...notRewritten,
        },
      },
      {
        name: `a relative ref whose target moves apart is rewritten from its holder, kept relative, ${w}`,
        root: tree('../t/x'),
        patch: { ops: [move(['t'], ['d'])] },
        ...o,
        expect: {
          ok: true,
          root: doc(
            undefined,
            held(box('r', undefined, leaf('y')), '../d/t/x'),
            box('d', undefined, box('t', undefined, leaf('x'))),
          ),
          codes: [],
          ...rewritten,
        },
      },
      {
        name: `a relative ref whose holder moves apart is rewritten from its new place, ${w}`,
        root: tree('../t/x'),
        patch: { ops: [move(['r'], ['d'])] },
        ...o,
        expect: {
          ok: true,
          root: doc(
            undefined,
            box('t', undefined, leaf('x')),
            box('d', undefined, held(box('r', undefined, leaf('y')), '../../t/x')),
          ),
          codes: [],
          ...rewritten,
        },
      },
      {
        name: `renaming the holder leaves a ref that names from its parent unchanged, ${w}`,
        root: tree('../t/x'),
        patch: { ops: [move(['r'], [], 'q')] },
        ...o,
        expect: {
          ok: true,
          root: doc(
            undefined,
            box('t', undefined, leaf('x')),
            box('d', undefined),
            held(box('q', undefined, leaf('y')), '../t/x'),
          ),
          codes: [],
          ...notRewritten,
        },
      },
      {
        name: `renaming the holder rewrites a ref that named its child through its old id: ./y, ${w}`,
        root: tree('../r/y'),
        patch: { ops: [move(['r'], [], 'q')] },
        ...o,
        expect: {
          ok: true,
          root: doc(
            undefined,
            box('t', undefined, leaf('x')),
            box('d', undefined),
            held(box('q', undefined, leaf('y')), './y'),
          ),
          codes: [],
          ...rewritten,
        },
      },
      {
        name: `renaming the target rewrites the ref, ${w}`,
        root: tree('../t/x'),
        patch: { ops: [move(['t'], [], 'u')] },
        ...o,
        expect: {
          ok: true,
          root: doc(
            undefined,
            held(box('r', undefined, leaf('y')), '../u/x'),
            box('d', undefined),
            box('u', undefined, leaf('x')),
          ),
          codes: [],
          ...rewritten,
        },
      },
      no(
        `removing the target of a relative ref leaves it dangling: refused, ${w}`,
        { ops: [{ op: 'remove', at: ['t', 'x'] }] },
        ['repr.patch.dangling'],
        options,
        tree('../t/x'),
      ),
      {
        name: `removing the target of a relative ref allowed: its inverse needs a rebinding, ${w}`,
        root: tree('../t/x'),
        patch: { ops: [{ op: 'remove', at: ['t', 'x'] }] },
        options: { ...options, allowDangling: true },
        expect: {
          ok: true,
          root: doc(
            undefined,
            held(box('r', undefined, leaf('y')), '../t/x'),
            box('t', undefined),
            box('d', undefined),
          ),
          codes: ['repr.patch.dangling'],
          inverseNeeds: { allowRebind: true },
        },
      },
      {
        name: `a relative ref resolves against its holder, not the root: removing /y leaves ./y alone, ${w}`,
        root: doc(undefined, held(box('r', undefined, leaf('y')), './y'), box('y', undefined)),
        patch: { ops: [{ op: 'remove', at: ['y'] }] },
        ...o,
        expect: { ok: true, root: doc(undefined, held(box('r', undefined, leaf('y')), './y')), codes: [] },
      },
      no(
        `a relative ref above the root names nothing: written, refused dangling, ${w}`,
        { ops: [{ op: 'set', at: ['t'], key: 'see', value: at('../../x'), where: 'custom' }] },
        ['repr.patch.dangling'],
        options,
        tree('../t/x'),
      ),
      no(
        `a relative ref in content with no address has no holder: written, refused dangling, ${w}`,
        {
          ops: [
            {
              op: 'insert',
              parent: [],
              place: { last: true },
              node: { kind: 'bag', id: 'g', children: [{ kind: 'item', custom: { see: at('.') } }] },
            },
          ],
        },
        ['repr.patch.dangling'],
        options,
        tree('../t/x'),
      ),
      {
        name: `a relative ref set by an op follows a later move of its target, ${w}`,
        root: tree('../t/x'),
        patch: {
          ops: [{ op: 'set', at: ['d'], key: 'see', value: at('../t/x'), where: 'custom' }, move(['t'], ['r'])],
        },
        ...o,
        expect: {
          ok: true,
          root: doc(undefined, held(box('r', undefined, leaf('y'), box('t', undefined, leaf('x'))), './t/x'), {
            ...box('d', undefined),
            custom: { see: at('../r/t/x') },
          }),
          codes: [],
        },
      },
      {
        name: `a relative ref in an inserted node resolves from the node, its moves after it followed, ${w}`,
        root: tree('../t/x'),
        patch: {
          ops: [
            {
              op: 'insert',
              parent: ['d'],
              place: { last: true },
              node: { ...box('n', undefined, leaf('m')), custom: { see: at('../../t/x') } },
            },
            move(['d'], ['t']),
          ],
        },
        ...o,
        expect: {
          ok: true,
          root: doc(
            undefined,
            held(box('r', undefined, leaf('y')), '../t/x'),
            box(
              't',
              undefined,
              leaf('x'),
              box('d', undefined, { ...box('n', undefined, leaf('m')), custom: { see: at('../../x') } }),
            ),
          ),
          codes: [],
        },
      },
    );
  }
  // a stored patch's op value resolves from the node the op writes, in its dry run; its `at` follows the rename
  cases.push({
    name: "a relative ref a stored patch's set writes resolves from the op's target, and moves with it",
    root: doc(
      undefined,
      box('t', undefined, leaf('x')),
      box('s', { step: step([{ op: 'set', at: ['t'], key: 'see', value: at('./x'), where: 'custom' }]) }),
    ),
    patch: { ops: [move(['t'], [], 'u')] },
    options: lang,
    expect: {
      ok: true,
      root: doc(
        undefined,
        box('s', { step: step([{ op: 'set', at: ['u'], key: 'see', value: at('./x'), where: 'custom' }]) }),
        box('u', undefined, leaf('x')),
      ),
      codes: [],
    },
  });
  // an outer move takes the op's target to another depth: the op's relative values are rewritten from there, and judged
  // in the old root from where the target was
  const inserted = (see: string) => ({ ...box('n', undefined), custom: { see: at(see) as Value } });
  cases.push(
    {
      name: "a stored insert's relative ref, its parent moved deeper: rewritten from the new place, never rebound",
      root: doc(
        undefined,
        box('t', undefined),
        box('d', undefined),
        box('e', undefined),
        box('s', { step: step([{ op: 'insert', parent: ['t'], place: { last: true }, node: inserted('../../d') }]) }),
      ),
      patch: { ops: [move(['t'], ['e'])] },
      options: lang,
      expect: {
        ok: true,
        root: doc(
          undefined,
          box('d', undefined),
          box('e', undefined, box('t', undefined)),
          box('s', {
            step: step([{ op: 'insert', parent: ['e', 't'], place: { last: true }, node: inserted('../../../d') }]),
          }),
        ),
        codes: [],
      },
    },
    {
      name: "a stored set's relative ref, its target moved deeper: rewritten from the new place, never rebound",
      root: doc(
        undefined,
        box('t', undefined),
        box('d', undefined),
        box('e', undefined),
        box('s', { step: step([{ op: 'set', at: ['t'], key: 'see', value: at('../d'), where: 'custom' }]) }),
      ),
      patch: { ops: [move(['t'], ['e'])] },
      options: lang,
      expect: {
        ok: true,
        root: doc(
          undefined,
          box('d', undefined),
          box('e', undefined, box('t', undefined)),
          box('s', { step: step([{ op: 'set', at: ['e', 't'], key: 'see', value: at('../../d'), where: 'custom' }]) }),
        ),
        codes: [],
      },
    },
  );
  cases.push(
    no(
      "a relative ref a stored patch's set writes that names nothing from its target is refused dangling",
      {
        ops: [
          {
            op: 'set',
            at: ['t'],
            key: 'step',
            value: step([{ op: 'set', at: ['t'], key: 'see', value: at('./nowhere'), where: 'custom' }]),
          },
        ],
      },
      ['repr.patch.dangling'],
      lang,
      doc(undefined, box('t', undefined, leaf('x'))),
    ),
  );
  return cases;
}
