/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import type { Node } from '@molstar/core/repr/tree';
import { checkSeqSpec, SeqLanguageVersion } from '@molstar/seq-core/lang';
import { headlessAnimation } from '../animation.js';
import { DefaultSeqViewerSpec } from '../default-spec.js';
import { createSeqViewer, type SeqViewer } from '../viewer.js';

// What the commonest mistakes in a spec written by hand say (core › language, Issues): the value that was written, and
// what fits where one is near. Whole texts: they are what a script's author has to go by.

interface Written {
  kind: string;
  id?: string;
  params?: Record<string, unknown>;
  children?: Written[];
}

/** A protein of four residues with a range and values, its letters and the range drawn. */
const spec = (): Written => ({
  kind: 'spec',
  params: { version: SeqLanguageVersion },
  children: [
    {
      kind: 'data',
      id: 'data',
      children: [
        { kind: 'sequence', id: 'p53', params: { alphabet: 'protein', letters: 'MEEP' } },
        { kind: 'ranges', id: 'site', params: { target: '/data/p53', rows: { start: [1], end: [3] } } },
        { kind: 'values', id: 'score', params: { target: '/data/p53', values: [1, 2, 3, 4] } },
      ],
    },
    {
      kind: 'views',
      id: 'views',
      children: [
        {
          kind: 'view',
          id: 'main',
          children: [
            {
              kind: 'section',
              id: 'protein',
              params: { of: '/data/p53' },
              children: [
                {
                  kind: 'track',
                  id: 'track',
                  children: [{ kind: 'layer', id: 'layer', params: { type: 'ranges', data: '/data/site' } }],
                },
              ],
            },
          ],
        },
      ],
    },
  ],
});

const find = (n: Written, id: string): Written | undefined =>
  n.id === id ? n : n.children?.map((c) => find(c, id)).find((x) => x);

/** The messages of the spec with a param of a node written another way (`undefined`: left out). */
function said(id: string, key: string, value: unknown) {
  const s = spec();
  const n = id === 'spec' ? s : find(s, id)!;
  if (value === undefined) delete n.params![key];
  else n.params![key] = value;
  return checkSeqSpec(s as unknown as Node).map((i) => i.message);
}

describe('a spec says', () => {
  it('nothing when it is right', () => {
    expect(checkSeqSpec(spec() as unknown as Node)).toEqual([]);
  });

  it.each<[what: string, id: string, key: string, value: unknown, says: string]>([
    ['a param misspelt', 'layer', 'colour', 'red', '`colour` is not a param it has: did you mean `color`?'],
    [
      'a value not allowed',
      'p53',
      'alphabet',
      'proteine',
      '`proteine` is not an allowed value: did you mean `protein`?',
    ],
    [
      'an address of nothing',
      'protein',
      'of',
      '/data/p54',
      '`/data/p54` names nothing in the spec: did you mean `/data/p53`?',
    ],
    ['an id for an address', 'protein', 'of', 'p53', '`p53` is not an address'],
    ['an address of another kind', 'site', 'target', '/data/score', '`/data/score` is a values, where sequence'],
    ['a letter of no alphabet', 'p53', 'letters', 'ME1P', '`1` (position 2, from 0) is no letter of protein'],
    ['no alphabet', 'p53', 'alphabet', undefined, 'The sequence has no alphabet'],
    ['a section past its sequence', 'protein', 'range', [1, 10], 'The range [1, 10) is past its 4 positions'],
    ['a section turned round', 'protein', 'range', [3, 1], 'The range [3, 1) ends before it starts'],
    [
      'a range past',
      'site',
      'rows',
      { start: [1], end: [30] },
      'The range [1, 30) is past the 4 positions of its target',
    ],
    ['too few values', 'score', 'values', [1, 2], 'There are 2 values for 4 positions'],
    ['a layer with no data', 'layer', 'data', undefined, 'A layer of type `ranges` has no `data`'],
    ['a layer of other data', 'layer', 'data', '/data/p53', 'A layer of type `ranges` draws ranges, not a sequence'],
    [
      'a version guessed',
      'spec',
      'version',
      '1.0.0',
      `The spec is written in version \`1.0.0\`; this reader takes up to ${SeqLanguageVersion}`,
    ],
  ])('%s', (_what, id, key, value, says) => {
    const messages = said(id, key, value);
    expect(messages).toHaveLength(1);
    expect(messages[0].slice(0, says.length)).toBe(says);
  });

  it('a kind misspelt; a long name is cut', () => {
    const s = spec();
    find(s, 'site')!.kind = 'range';
    expect(checkSeqSpec(s as unknown as Node)[0].message).toBe('`range` is not a kind of seq: did you mean `ranges`?');
    expect(said('layer', 'x'.repeat(1000), 1)[0]).toBe(`\`${'x'.repeat(39)}…\` is not a param it has`);
  });
});

describe('a viewer says', () => {
  let v: SeqViewer | undefined;
  afterEach(() => {
    v?.retire();
    v = undefined;
  });
  const make = () =>
    (v = createSeqViewer({ ...DefaultSeqViewerSpec(), ui: undefined, animation: headlessAnimation().port }));

  it('what is no spec is not a spec, never that it is too large', async () => {
    await expect(make().load({ sequence: 'MEEP' } as unknown as Node)).rejects.toThrow(
      'The spec is not loaded: A node is not a record with a kind. A node is a record with a `kind`; `children` is a list of nodes',
    );
  });

  it('a view that is not there, until the next document', async () => {
    const viewer = make();
    await viewer.load(spec() as unknown as Node, { view: 'main' });
    expect(viewer.behaviorIssues.value).toMatchObject([
      {
        message: '`main` is no view of the spec, so nothing is drawn: did you mean `/views/main`?',
        hint: '/views/main',
      },
    ]);
    await viewer.load(spec() as unknown as Node, { view: '/views/mian' });
    expect(viewer.behaviorIssues.value.map((i) => i.message)).toEqual([
      '`/views/mian` is no view of the spec, so nothing is drawn: did you mean `/views/main`?',
    ]);
    await viewer.load(spec() as unknown as Node, { view: '/views/main' });
    expect(viewer.behaviorIssues.value).toEqual([]);
  });

  it('the nearest command, and the address that names nothing', async () => {
    const viewer = make();
    await viewer.load(spec() as unknown as Node);
    expect(viewer.execute('view.zoom-inn', {})).toBe('No command "view.zoom-inn": did you mean "view.zoom-in"?');
    expect(viewer.execute('nope', {})).toBe('No command "nope"');
    expect(viewer.addresses.focus('/data/q')).toMatchObject({ message: '`/data/q` names nothing in the spec' });
  });
});
