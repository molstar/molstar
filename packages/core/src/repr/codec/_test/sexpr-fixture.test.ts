/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The S-expression reader reads every text as it did when the fixture was recorded: the same tree, the same issues
// (code, offset, path, hint, message), the same forms (sexpr-corpus.ts). The quick lane compares the corpus whole; the
// medium lane a larger seeded sweep, by a hash of each text's record. `node sexpr-fixture.mjs --update` records both
// again: a change of the reader's rules, reviewed as one.

import { readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { describe, expect, it } from 'vitest';
import { corpus, hashOf, recordOf, sweep } from './sexpr-corpus.js';

const Update = process.env.MOLSTAR_SEXPR_FIXTURE_UPDATE === '1';
const FixtureFile = join(import.meta.dirname, 'sexpr-fixture.jsonl');
const SweepFile = join(import.meta.dirname, 'sexpr-sweep.fixture.txt');
const SweepCount = 4000;

describe('repr/codec: the S-expression reader against its fixture', () => {
  it('reads the corpus as recorded', () => {
    const texts = corpus();
    if (Update) {
      const lines = texts.map((text) => JSON.stringify({ text, readings: recordOf(text) }));
      writeFileSync(FixtureFile, `${lines.join('\n')}\n`);
    }
    const recorded = readFileSync(FixtureFile, 'utf8')
      .split('\n')
      .filter((l) => l.length)
      .map((l) => JSON.parse(l) as { text: string; readings: unknown[] });
    expect(recorded.map((r) => r.text)).toEqual(texts);
    for (const { text, readings } of recorded) expect(recordOf(text), JSON.stringify(text)).toEqual(readings);
  });

  it('reads the seeded sweep as recorded', { tags: ['medium'] }, () => {
    const hashes = sweep(SweepCount).map((text) => hashOf(recordOf(text)));
    if (Update) writeFileSync(SweepFile, `${hashes.join('\n')}\n`);
    const recorded = readFileSync(SweepFile, 'utf8')
      .split('\n')
      .filter((l) => l.length);
    expect(recorded.length).toBe(SweepCount);
    const texts = sweep(SweepCount);
    for (let k = 0; k < SweepCount; k++) expect(hashes[k], JSON.stringify(texts[k])).toBe(recorded[k]);
  });
});
