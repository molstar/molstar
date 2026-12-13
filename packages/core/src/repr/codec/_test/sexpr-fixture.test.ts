/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The S-expression reader reads every text as it did when the fixture was recorded: the same tree, the same issues
// (code, offset, path, hint, message), the same forms (sexpr-corpus.ts). The quick lane compares the corpus whole, by
// text, so the corpus's order moves no record; the medium lane a larger seeded sweep, by a hash of each text's record.
// `node sexpr-fixture.mjs --update` appends the records of new texts and keeps every existing one; it refuses to
// change or drop one (naming them) unless given `--rules` too: a changed record is a change of the reader's rules,
// reviewed as one.

import { readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { describe, expect, it } from 'vitest';
import { corpus, hashOf, recordOf, sweep } from './sexpr-corpus.js';

const Update = process.env.MOLSTAR_SEXPR_FIXTURE_UPDATE === '1';
const Rules = process.env.MOLSTAR_SEXPR_FIXTURE_RULES === '1';
const FixtureFile = join(import.meta.dirname, 'sexpr-fixture.jsonl');
const SweepFile = join(import.meta.dirname, 'sexpr-sweep.fixture.txt');
const SweepCount = 4000;

interface Entry {
  readonly text: string;
  readonly readings: unknown[];
}

const short = (text: string) => JSON.stringify(text.length > 100 ? `${text.slice(0, 100)}…` : text);

/** Throws, naming them, when an update would change or drop records and `--rules` was not given. */
function guard(changed: readonly string[], dropped: readonly string[]) {
  if (Rules || (!changed.length && !dropped.length)) return;
  const lines = [...changed.map((t) => `  changed: ${t}`), ...dropped.map((t) => `  dropped: ${t}`)];
  throw new Error(
    `--update would change ${changed.length} and drop ${dropped.length} existing records, a change of the reader's ` +
      `rules or of the corpus (--update --rules records it):\n${lines.join('\n')}`,
  );
}

/**
 * The records kept in their order, each text once (a changed one rewritten, a dropped one gone: `--rules` only), new
 * texts appended.
 */
function updated(recorded: readonly Entry[], current: readonly Entry[]): Entry[] {
  const now = new Map(current.map((e) => [e.text, e]));
  const same = (e: Entry) => JSON.stringify(now.get(e.text)!.readings) === JSON.stringify(e.readings);
  guard(
    recorded.filter((e) => now.has(e.text) && !same(e)).map((e) => short(e.text)),
    recorded.filter((e) => !now.has(e.text)).map((e) => short(e.text)),
  );
  const out: Entry[] = [];
  const seen = new Set<string>();
  // a text recorded twice is kept once, at its first place
  for (const e of [...recorded.filter((r) => now.has(r.text)).map((r) => now.get(r.text)!), ...current]) {
    if (seen.has(e.text)) continue;
    out.push(e);
    seen.add(e.text);
  }
  return out;
}

function readLines(file: string): string[] {
  return readFileSync(file, 'utf8')
    .split('\n')
    .filter((l) => l.length);
}

describe('repr/codec: the S-expression reader against its fixture', () => {
  it('reads the corpus as recorded', () => {
    const texts = corpus();
    let recorded = readLines(FixtureFile).map((l) => JSON.parse(l) as Entry);
    if (Update) {
      recorded = updated(
        recorded,
        texts.map((text) => ({ text, readings: recordOf(text) })),
      );
      writeFileSync(FixtureFile, `${recorded.map((e) => JSON.stringify(e)).join('\n')}\n`);
    }
    const inFixture = new Set(recorded.map((e) => e.text));
    const inCorpus = new Set(texts);
    expect(texts.filter((t) => !inFixture.has(t)).map(short), 'texts not recorded (--update appends them)').toEqual([]);
    expect(
      recorded.filter((e) => !inCorpus.has(e.text)).map((e) => short(e.text)),
      'records of no text',
    ).toEqual([]);
    for (const { text, readings } of recorded) expect(recordOf(text), JSON.stringify(text)).toEqual(readings);
  });

  it('reads the seeded sweep as recorded', { tags: ['medium'] }, () => {
    const texts = sweep(SweepCount);
    const hashes = texts.map((text) => hashOf(recordOf(text)));
    let recorded = readLines(SweepFile);
    if (Update) {
      // by place: the sweep's seed makes its texts a fixed sequence
      guard(
        recorded.flatMap((h, k) => (k < SweepCount && h !== hashes[k] ? [short(texts[k])] : [])),
        recorded.slice(SweepCount).map((_, k) => `sweep text ${SweepCount + k}`),
      );
      recorded = hashes;
      writeFileSync(SweepFile, `${hashes.join('\n')}\n`);
    }
    expect(recorded.length).toBe(SweepCount);
    for (let k = 0; k < SweepCount; k++) expect(hashes[k], JSON.stringify(texts[k])).toBe(recorded[k]);
  });
});
