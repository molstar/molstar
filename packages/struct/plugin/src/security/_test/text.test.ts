/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { SecurityRefusal } from '../codes.js';
import { checkLinkCommand, checkRunOrigin, checkSafeFlag } from '../links.js';
import { plainText, quoteText, redactLocation, redactText, stripControls } from '../text.js';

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

describe('locations are redacted (F-SEC-6)', () => {
  it('without credentials, query and fragment', () => {
    expect(redactLocation('https://user:pass@example.org/a/b.cif?token=abc#x')).toBe('https://example.org/a/b.cif?…');
    expect(redactLocation('https://example.org/a/b.cif')).toBe('https://example.org/a/b.cif');
    expect(redactLocation('data/1cbs.cif?sig=1')).toBe('data/1cbs.cif?…');
    expect(redactLocation(`data:text/plain;base64,${'A'.repeat(100)}`)).toBe('data:…');
    expect(redactLocation('blob:https://example.org/1234')).toBe('blob:…');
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
  });

  it('the flag is checked: a safe command only views or reads, a commit only when it changes visibility', () => {
    expect(checkSafeFlag(focus)).toBeUndefined();
    expect(checkSafeFlag({ id: 'x.remove', effect: 'commit', safe: true })).toContain('flagged safe');
    expect(checkSafeFlag({ id: 'x.toggle', effect: 'commit', safe: true }, true)).toBeUndefined();
    expect(checkSafeFlag({ id: 'export.image', effect: 'output', safe: true })).toContain('output');
    expect(checkSafeFlag(load)).toBeUndefined();
  });
});
