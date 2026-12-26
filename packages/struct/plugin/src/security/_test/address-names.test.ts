/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { expect, it } from 'vitest';
import { AddressNames } from '../address-names.js';

// plugin › Loading, An address in words

it('two files of one name are numbered, each always the same', () => {
  const names = new AddressNames();
  expect(names.of('https://a.test/get?code=A')).toBe('get?…');
  expect(names.of('https://a.test/get?code=B')).toBe('get?… (2)');
  expect(names.of('https://a.test/get?code=A')).toBe('get?…');
  expect(names.of('https://a.test/get?id=1cbs')).toBe('get?id=1cbs');
  expect(names.of('https://a.test/x.cif?v=1')).toBe('x.cif');
  expect(names.of('https://b.test/x.cif?v=1')).toBe('x.cif (2)');
});

it('one asked for with another key or password is the same file', () => {
  const names = new AddressNames();
  for (const by of ['u:P@a.test/x.cif?token=A', 'a.test/x.cif?token=B'])
    expect(names.of(`https://${by}&X-Amz-Date=${by.length}#f`)).toBe('x.cif');
});

it('pasted data and dropped files are not', () => {
  const names = new AddressNames();
  for (const n of [1, 2]) expect(names.of(`data:,${n}`)).toBe('pasted data');
  for (const n of [1, 2]) expect(names.of(`blob:https://a.test/${n}`)).toBe('File');
});
