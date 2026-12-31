/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { askedInWords } from '@molstar/core/util/areas-in-words';
import { exportsOf, needsOf, referenceOf } from '../find.js';

const ask = (need: string, entries: ReturnType<typeof needsOf>) =>
  askedInWords(need, [{ name: 'all', about: 'all', entries }]);

describe('what the installed Mol* has for a need', () => {
  it('a row of the map: what to use, from where, and what is not to be written', () => {
    const needs = needsOf(
      [
        '## What to use for what',
        '',
        '| You need       | Use            | It is        | No need to write |',
        '| -------------- | -------------- | ------------ | ---------------- |',
        '| a label        | `label()`      | here         | an overlay       |',
        '| pictures, Node | `@molstar/x`   | that package | a renderer       |',
        '',
        '## Next',
        '| not | a | need | here |',
      ].join('\n'),
    );
    expect(needs).toEqual([
      { name: 'a label', about: 'use `label()`', more: ['No need to write: an overlay'] },
      { name: 'pictures, Node', about: 'use `@molstar/x` (that package)', more: ['No need to write: a renderer'] },
    ]);
  });

  it('the parts and the commands of the reference, with the feature that brings one', () => {
    const entries = referenceOf(
      '# X\n\n## Parts\n\n### `show`\n\nDraws it.\n\n```ts\nshow(type: string)\n```\n\n## Commands\n\n- `focus.set` `{ target }`: Focus\n\n### With the feature `Volume`\n\n- `volume.set-isovalue` `{ ref }`: Set isovalue\n',
    );
    expect(entries.map((e) => [e.name, e.takes, e.about])).toEqual([
      ['show', undefined, 'Draws it.'],
      ['focus.set', '{ target }', 'Focus'],
      ['volume.set-isovalue', '{ ref }', 'Set isovalue (with the feature Volume)'],
    ]);
    expect(ask('show', entries)).toContain('show(type: string)');
  });

  it('a function of a library by its words, with its import; the header is not said of the first', () => {
    const entries = exportsOf(
      '/**\n * Copyright (c)\n *\n * @author X\n */\nexport declare function first(): void;\n/** The best alignment. Slow. */\nexport declare function globalAlign(a: string): number;\n',
      '@molstar/core/algorithms/sequence/needleman-wunsch',
    );
    expect(entries[0].about).toBe("import { first } from '@molstar/core/algorithms/sequence/needleman-wunsch'");
    expect(ask('align sequences', entries)).toContain(
      "globalAlign: The best alignment. import { globalAlign } from '@molstar/core/algorithms/sequence/needleman-wunsch'",
    );
    expect(ask('globalAlign', entries)).toContain('globalAlign(a: string): number;');
  });
});
