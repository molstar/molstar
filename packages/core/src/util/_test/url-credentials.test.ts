/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { expect, it } from 'vitest';
import { isBounded, itWithin } from '@molstar/test-harness/timing';
import { mayHoldPassword, withoutPassword, withoutPasswordsIn } from '../url-credentials.js';

it('an address without its credentials, nor those of one inside it', () => {
  expect(withoutPassword('https://u:P@a.test/x?k=1')).toBe('https://a.test/x?k=1');
  expect(withoutPassword('https://a.test/?u=https%3A%2F%2Fu%3AP%40b.test%2Fx')).toBe(
    'https://a.test/?u=https%3A%2F%2Fb.test%2Fx',
  );
  expect(withoutPassword('https://a.test/npm:x@1.2.0/y')).toBe('https://a.test/npm:x@1.2.0/y');
});

it('what may be one and cannot be told is kept, and said', () => {
  expect(withoutPassword('https://a.test/?q=a:b@c.d')).toBe('https://a.test/?q=a:b@c.d');
  expect(mayHoldPassword('https://a.test/?q=a:b@c.d')).toBe(true);
  expect(mayHoldPassword('https://a.test/?q=1')).toBe(false);
});

it.each([
  ['![a](https://u:P@a.test/x.png) and wss://u@b.test/', '![a](https://a.test/x.png) and wss://b.test/'],
  ['{"url":"https:\\/\\/u:P@a.test\\/x"}', '{"url":"https:\\/\\/a.test\\/x"}'],
  [
    '<a href="https://p.test/?u=https%3A%2F%2Fu%3AP%40a.test%2Fx">',
    '<a href="https://p.test/?u=https%3A%2F%2Fa.test%2Fx">',
  ],
  ['https://u:P@a.test/x', 'https://a.test/x'],
  ...['[a](https://a.test)me@b.test', 'https://a.test, me@b.test', 'chain A@1:https', 'mailto:me@b.test'].map((t) => [
    t,
    t,
  ]),
])('a text: %s', (text, out) => {
  expect(withoutPasswordsIn(text)).toBe(out);
});

it('of several `@` in a parameter, the last before a host ends the credentials', () => {
  expect(withoutPassword('https://a.test/?u=u:P@b.test@c.test:80/x')).toBe('https://a.test/?u=c.test:80/x');
  expect(withoutPassword('https://a.test/?u=u:P@b.test/x&v=w:Q@c.test/y')).toBe(
    'https://a.test/?u=b.test/x&v=c.test/y',
  );
  // (a password as long as it likes)
  expect(withoutPassword(`https://a.test/?u=u:${'P=:@'.repeat(20000)}@b.test/x`)).toBe('https://a.test/?u=b.test/x');
});

// (a stranger's address must not stop the page at every save)
itWithin('a long address of nothing but beginnings is read once', (within) => {
  const n = isBounded(within) ? 100_000 : 200;
  for (const part of ['=https:a:', '=a:', '%3D%253A', '=a:b@c.1', '://', '@', '%25'])
    for (const end of [' @', '@', '@b.test']) {
      const address = `https://a.test/?=a:${part.repeat(n)}${end}`;
      within(500, () => [withoutPassword(address), mayHoldPassword(address), withoutPasswordsIn(`see ${address}`)]);
    }
});
