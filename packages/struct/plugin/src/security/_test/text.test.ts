/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { SecurityRefusal } from '../codes.js';
import { checkLinkCommand, checkRunOrigin, checkSafeFlag } from '../links.js';
import { nameInWords, oneLine, plainText, quoteText, redactLocation, redactText, stripControls } from '../text.js';

describe('F-SEC-5: text from data is plain text', () => {
  it('EC-286: control and bidi override characters are stripped; tab and newline kept', () => {
    expect(stripControls('evil‮gnp.exe')).toBe('evilgnp.exe');
    expect(stripControls('a⁦b⁩c\u0000d\u007fe\u009bf')).toBe('abcdef');
    expect(stripControls('a\tb\nc')).toBe('a\tb\nc');
    expect(stripControls('Lysozyme C')).toBe('Lysozyme C');
  });

  it('EC-286: a megabyte-long label is cut at the configured length with the full text kept for the hover', () => {
    const label = 'A'.repeat(1024 * 1024);
    const p = plainText(label, 256);
    expect(Array.from(p.text)).toHaveLength(256);
    expect(p.text.endsWith('…')).toBe(true);
    expect(p.cut).toBe(true);
    expect(p.full).toBe(label);
    expect(plainText('short', 256)).toEqual({ text: 'short', full: 'short', cut: false });
  });

  it('EC-286: a cut never splits a character outside the basic plane', () => {
    const p = plainText('🧬'.repeat(10), 4);
    expect(p.text).toBe('🧬🧬🧬…');
  });

  it('markup in a label is kept as its characters (the views write it as a text node), only controls go', () => {
    const s = '<img src=x onerror=alert(1)>\u202e<script>alert(2)</script>';
    expect(plainText(s).text).toBe('<img src=x onerror=alert(1)><script>alert(2)</script>');
  });

  it('EC-229: an untrusted text that reads as a sentence is quoted', () => {
    expect(quoteText('Uploaded by ‮eve').text).toBe('“Uploaded by eve”');
  });
});

describe('a name or a text of a file in a line of words', () => {
  it('never makes a line of its own', () => {
    for (const end of ['\n', '\r\n', '\r', '\v', '\f', '\u0085', '\u2028', '\u2029'])
      expect(oneLine(`a${end}problem: b`)).toBe('a problem: b');
    expect(oneLine('  a\tb')).toBe('  a b');
  });

  it('holds nothing unseen: controls, directions, no width, tags, half a character', () => {
    expect(oneLine('a\u0000\u001b\u007f\u061c\u200e\u200f\u202e\u2066b')).toBe('ab');
    expect(oneLine('a\u00ad\u180e\u200b\u200c\u200d\u2060\ufeff\u{e0041}b')).toBe('ab');
    expect(oneLine('a\ud83d')).toBe('a\ufffd');
    expect(oneLine('👩‍🔬')).toBe('👩‍🔬');
  });

  it('is cut between whole characters, one of endless marks too', () => {
    expect(oneLine('👩‍🔬'.repeat(5), 3)).toBe('👩‍🔬👩‍🔬…');
    expect(oneLine('abc', 3)).toBe('abc');
    expect(oneLine(`a${'\u0301'.repeat(20_000)}b`, 3).length).toBeLessThan(200);
    expect(oneLine('A'.repeat(1 << 20), 10)).toBe(`${'A'.repeat(9)}…`);
  });

  it('is quoted where it is more than a word', () => {
    expect(['A', "O5'", 'HEM', '1CRN', 'A-2', 'H5"'].map((n) => nameInWords(n))).toEqual([
      'A',
      "O5'",
      'HEM',
      '1CRN',
      'A-2',
      'H5"',
    ]);
    expect(nameInWords(' RETINOIC  "ACID" ')).toBe(`"RETINOIC 'ACID'"`);
    expect(nameInWords('X'.repeat(100), 10)).toBe(`${'X'.repeat(9)}…`);
  });

  it("is quoted where it reads as the program's own: a mark, one of its words, a space no pattern knows", () => {
    expect(['(hidden)', 'none', 'None', 'hidden', '-', '; x'].map((n) => nameInWords(n))).toEqual([
      '"(hidden)"',
      '"none"',
      '"None"',
      '"hidden"',
      '"-"',
      '"; x"',
    ]);
    expect(nameInWords('none\u2800here')).toBe('"none here"');
    expect(nameInWords('no\u200bne')).toBe('"none"');
  });

  it('keeps the joiners a script is written with, and no other', () => {
    for (const word of ['می\u200cخواهم', 'ශ්\u200dරී', 'क्\u200dष']) expect(nameInWords(word)).toBe(word);
    expect(nameInWords('A\u200cB')).toBe('AB');
    expect(oneLine('می\u200c')).toBe('می');
  });
});

describe('locations are redacted (F-SEC-6)', () => {
  it('without credentials, query and fragment', () => {
    expect(redactLocation('https://user:pass@example.org/a/b.cif?token=abc#x')).toBe('https://example.org/a/b.cif?…');
    expect(redactLocation('https://u:pass@example.org/get?id=1cbs')).toBe('https://example.org/get?id=1cbs');
    expect(redactLocation('https://example.org/get?id=1cbs&token=abc')).toBe('https://example.org/get?id=1cbs&…');
    expect(redactText('No https://example.org/get?id=1cbs&…')).toBe('No https://example.org/get?id=1cbs&…');
    expect(redactLocation('https://example.org/a/b.cif')).toBe('https://example.org/a/b.cif');
    expect(redactLocation('data/1cbs.cif?sig=1')).toBe('data/1cbs.cif?…');
    expect(redactLocation(`data:text/plain;base64,${'A'.repeat(100)}`)).toBe('data:…');
    expect(redactLocation('blob:https://example.org/1234')).toBe('blob:…');
    expect(redactLocation('file:///Users/somebody/secret/my.cif')).toBe('my.cif');
  });

  it('every location in a message, for the log and toasts', () => {
    expect(redactText('Failed to fetch https://x.org/a?key=SECRET (404); see https://y.org/b')).toBe(
      'Failed to fetch https://x.org/a?… (404); see https://y.org/b',
    );
  });

  it('a refusal message names the location redacted, its detail whole', () => {
    const r = new SecurityRefusal('struct.security.location-refused', 'refused', 'https://a:b@x.org/p?k=1');
    expect(r.message).toBe('https://x.org/p?…: refused');
    expect(r.detail).toBe('https://a:b@x.org/p?k=1');
  });
});

describe('F-SEC-4: safe links', () => {
  const focus = { id: 'focus.set', effect: 'view' as const, safe: true };
  const load = { id: 'data.load-url', effect: 'commit' as const };

  it('EC-284: a link to an unsafe command is refused naming the command; it never runs', () => {
    expect(checkLinkCommand('data.load-url', load)).toEqual({
      allowed: false,
      code: 'struct.security.link-refused',
      reason: 'runs `data.load-url`: not allowed from a description',
    });
    expect(checkLinkCommand('focus.set', focus)).toEqual({ allowed: true });
    expect(checkLinkCommand('nope', undefined)).toMatchObject({ allowed: false });
  });

  it('config.security.linkCommands only narrows the flagged set', () => {
    expect(checkLinkCommand('focus.set', focus, ['camera.*'])).toMatchObject({ allowed: false });
    expect(checkLinkCommand('focus.set', focus, ['focus.*']).allowed).toBe(true);
    expect(checkLinkCommand('data.load-url', load, ['data.load-url']).allowed).toBe(false);
  });

  it('a run from another origin is not judged by the link rules', () => {
    expect(checkRunOrigin(load, 'person').allowed).toBe(true);
    expect(checkRunOrigin(load, 'link').allowed).toBe(false);
    // what gives something out is a person's or the page's to ask for, whatever flags it
    const save = { id: 'export.image', effect: 'output', safe: true } as const;
    expect((['person', 'host', 'script', undefined] as const).map((o) => checkRunOrigin(save, o).allowed)).toEqual([
      true,
      true,
      true,
      true,
    ]);
    expect((['url', 'file', 'link'] as const).map((o) => checkRunOrigin(save, o).allowed)).toEqual([
      false,
      false,
      false,
    ]);
  });

  it('the flag is checked: a safe command only views or reads, a commit only when it changes visibility', () => {
    expect(checkSafeFlag(focus)).toBeUndefined();
    expect(checkSafeFlag({ id: 'x.remove', effect: 'commit', safe: true })).toContain('flagged safe');
    expect(checkSafeFlag({ id: 'x.toggle', effect: 'commit', safe: true }, true)).toBeUndefined();
    expect(checkSafeFlag({ id: 'export.image', effect: 'output', safe: true })).toContain('output');
    expect(checkSafeFlag(load)).toBeUndefined();
  });
});
