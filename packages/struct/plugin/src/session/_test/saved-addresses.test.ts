/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */
// @vitest-environment node

import { expect, it } from 'vitest';
import { redactText } from '../../security/text.js';
import { sessionReads } from '../reads.js';
import { keysOf, mayHoldPassword, withoutPassword, withoutPasswords } from '../addresses.js';

// What a session's file may hold of an address (plugin › Security › Redaction).

it.each([
  ['https://u:P@a.test/x.cif?token=T', 'https://a.test/x.cif?token=T'],
  ['https:u:P@a.test/x.cif', 'https:a.test/x.cif'],
  ['https://u:P@w@a.test/x', 'https://a.test/x'],
  ['https://p.test/https://u:P@a.test/x', 'https://p.test/https://a.test/x'],
  ['https://p.test/?u=https%3A%2F%2Fu%3AP%40a.test%2Fx', 'https://p.test/?u=https%3A%2F%2Fa.test%2Fx'],
  ['https://p.test/?u=//u:P@a.test/x', 'https://p.test/?u=//a.test/x'],
  ['https://p.test/?u=%2F%2Fu%3AP%40a.test%2Fx', 'https://p.test/?u=%2F%2Fa.test%2Fx'],
  [
    'https://p.test/?u=https%253A%252F%252Fu%253AP%2540a.test%252Fx',
    'https://p.test/?u=https%253A%252F%252Fa.test%252Fx',
  ],
  ['https://a.test/x?u=https%3A%2F%2Fb.test%2Fy%40z', 'https://a.test/x?u=https%3A%2F%2Fb.test%2Fy%40z'],
  ['https://a.test/pkg@5.0/x.cif?by=a@b.c', 'https://a.test/pkg@5.0/x.cif?by=a@b.c'],
  // a parameter's address without its `//`
  ['https://p.test/?u=user:PASS@b.test/x', 'https://p.test/?u=b.test/x'],
  ['https://p.test/?a=1&u=user%3APA%40SS%40b.test%3A80%2Fx&c=2', 'https://p.test/?a=1&u=b.test%3A80%2Fx&c=2'],
  ['https://p.test/?u=https:user:PASS@b.test/x', 'https://p.test/?u=https:b.test/x'],
  ['https://p.test/?u=user%253APASS%2540localhost%252Fx', 'https://p.test/?u=localhost%252Fx'],
  // no credentials: a mail address, a package, a time
  ...[
    'https://p.test/?by=mailto:a@b.test',
    'https://p.test/?by=mailto%3Aa%40b.test',
    'https://p.test/?p=npm:react@18.2.0',
    'https://p.test/?t=12:30@noon',
    // read as credentials before a host by nothing after it
    'https://p.test/?q=a:b@c.d',
    'https://p.test/a:b@c.d/x',
  ].map((kept) => [kept, kept]),
])('%s is saved as %s', (address, saved) => {
  expect(withoutPassword(address)).toBe(saved);
});

it('what a session reads that is not in it: its files, once; what its texts and steps name; the servers', () => {
  const url = 'https://a.test/x.cif';
  const node = (kind: string, params: object) => ({ kind, params });
  const reads = sessionReads({
    kind: 'session',
    children: [
      {
        kind: 'data',
        children: [
          node('download', { url }),
          node('download', { url: './y' }),
          node('stream', { serverUrl: 'https://maps.test' }),
        ],
      },
      {
        kind: 'snapshots',
        children: [
          node('step', {
            description: `![a](https://a.test/a.png) ![x](${url})`,
            source: 'https://a.test/story.mvsj',
            tree: { params: { url } },
          }),
          node('step', { description: '![no](https://a.test/no.png)', 'description-format': 'plaintext' }),
          node('step', { engine: { onLoadMarkdownCommands: { 'play-audio': 'https://a.test/s.mp3' } } }),
        ],
      },
    ],
  } as never);
  expect(reads).toEqual({
    addresses: [url],
    told: ['https://a.test/a.png', 'https://a.test/s.mp3'],
    servers: ['https://maps.test'],
  });
});

it('a tree is written anew only where one was', () => {
  const kept = { kind: 'download', params: { url: 'https://a.test/x' } };
  const root = {
    kind: 'session',
    children: [
      kept,
      { kind: 'pack', params: { source: { name: 'url', params: 'https://u:P@a.test/p' }, at: [1, 2] } },
      { kind: 'step', params: { description: '![](https://u:P@a.test/d)' } },
      { kind: 'sky', params: { faces: { name: 'urls', params: { nx: 'https://u:P@a.test/n' } }, text: 'u:P@a' } },
    ],
  };
  const before = JSON.stringify(root);
  const out = withoutPasswords(root as never);
  expect(JSON.stringify(out)).toBe(before.replaceAll('u:P@a.test', 'a.test'));
  expect(JSON.stringify(root)).toBe(before);
  expect(out.children![0]).toBe(kept);
});

it.each([
  ['?token=T', ['token']],
  ['?a=1&X-Amz-Signature=T', ['X-Amz-Signature']],
  ['?access_key=T', ['access_key']],
  ['?sig=T', ['sig']],
  ['/x.cif;jsessionid=T', ['jsessionid']],
  ['?u=https%3A%2F%2Fb.test%2F%3Ftoken%3DT', ['token']],
  ['?token=', []],
  ['?author=x&design=1&id=1cbs', []],
  ['/x.cif', []],
])('https://a.test%s has keys: %s', (rest, has) => {
  expect(keysOf(`https://a.test${rest}`)).toEqual(has);
});

it.each(['x.cif;jsessionid=T0K', 'x.cif&token=T0K', 'x.cif%253Ftoken%253DT0K', 'x.cif%26token%3DT0K'])(
  'a message has nothing of %s but the file',
  (path) => {
    const said = redactText(`cannot read https://a.test/${path} now`);
    expect(said).toContain('https://a.test/x.cif');
    expect(said).not.toContain('T0K');
  },
);

it.each([
  ['https://p.test/?q=a:b@c.d', true],
  ['https://p.test/?q=a%3Ab%40c.d', true],
  ['https://p.test/a:b@c.d/x', true],
  ['https://p.test/?p=npm:react@18.2.0', false],
  ['https://p.test/?by=mailto:a@b.test', false],
  ['https://p.test:80/pkg@5.0/x.cif?by=a@b.c', false],
])('%s may hold a password that is kept: %s', (address, may) => {
  expect(withoutPassword(address)).toBe(address);
  expect(mayHoldPassword(address)).toBe(may);
});
