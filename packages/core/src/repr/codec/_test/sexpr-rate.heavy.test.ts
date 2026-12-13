/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @module-tag heavy

import { itWithin, ratioWithin } from '@molstar/test-harness/timing';
import { describe, expect } from 'vitest';
import { JsonCodec } from '../../codecs/json/index.js';
import { parseSexpr, readForms } from '../../codecs/sexpr/index.js';
import type { AtomsDialect } from '../../tree/index.js';
import { specText } from './spec-text.js';

// The S-expression reader's rate on a seeded spec (spec-text.ts: `specText()`, seed `SpecSeed`, 10^5 nodes of a
// symbol, a quantity and a string; 6.84 MB in the `typed` dialect, which the `strings` rows read too). The goals, on
// the reference machine (an Apple M4, Node 26): `readForms` 30 MB/s in `typed` and 45 MB/s in `strings`, `parseSexpr`
// 25 and 35 MB/s. The bounds are the goals' times with room for a slower machine; the ratios to `JsonCodec.decode` of
// the same tree (best of five, alternating) hold on any machine.

/** Milliseconds a reading of the spec may take: twice its goal's time on the reference machine. */
const BoundMs: Record<'readForms' | 'parseSexpr', Record<AtomsDialect, number>> = {
  readForms: { typed: 460, strings: 300 },
  parseSexpr: { typed: 550, strings: 400 },
};
/**
 * Times `JsonCodec.decode` of the same tree a reading may take, a row a reader and a column a dialect: its time over
 * the decode's, measured alternating, on the reference machine 1.0 and 0.75 (`readForms`), 1.25 and 1.1
 * (`parseSexpr`), with a fourth or more of room.
 */
const Ratio: Record<'readForms' | 'parseSexpr', Record<AtomsDialect, number>> = {
  readForms: { typed: 1.3, strings: 1.0 },
  parseSexpr: { typed: 1.6, strings: 1.45 },
};

describe('repr/codec: the S-expression reader at its rate', () => {
  const text = specText();

  for (const atoms of ['typed', 'strings'] as const) {
    const json = JsonCodec.encode(parseSexpr(text, { atoms }).node!);

    itWithin(`readForms reads the spec in the ${atoms} dialect`, (within) => {
      const { forms, issues } = within(BoundMs.readForms[atoms], () => readForms(text, { atoms }));
      expect([forms.length, issues.length]).toEqual([1, 0]);
    });

    itWithin(`parseSexpr reads the spec in the ${atoms} dialect`, (within) => {
      const { node, issues } = within(BoundMs.parseSexpr[atoms], () => parseSexpr(text, { atoms }));
      expect([node?.children?.length, issues.length]).toEqual([1000, 0]);
    });

    itWithin(`the readers stay within their ratios to the JSON codec's in the ${atoms} dialect`, (within) => {
      const decode = () => JsonCodec.decode(json);
      ratioWithin(within, Ratio.readForms[atoms], decode, () => readForms(text, { atoms }));
      ratioWithin(within, Ratio.parseSexpr[atoms], decode, () => parseSexpr(text, { atoms }));
    });
  }
});
