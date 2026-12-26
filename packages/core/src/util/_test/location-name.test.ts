/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { expect, it } from 'vitest';
import { locationName } from '../location-name.js';

it.each([
  ['https://a.test/x/1cbs.cif?token=T#f', '1cbs.cif'],
  ['https://user:PASS@a.test/1cbs%20b.cif', '1cbs b.cif'],
  ['https://user:PASS@a.test/?id=1cbs', 'a.test/?id=1cbs'],
  ['https://a.test:8080', 'a.test:8080'],
  ['//user:PASS@a.test/?token=T', 'a.test/?…'],
  ['https://a.test/get?id=1cbs', 'get?id=1cbs'],
  ['get?id=1cbs', 'get?id=1cbs'],
  ['https://a.test/v2/download.php?id=1crn&token=T&x=1#f', 'download.php?id=1crn&…'],
  ['https://a.test/get?access_key=T', 'get?…'],
  ...['code', 'otp', 'pin', 'pw', 'ticket', 'cred', 'hmac', 'bearer', 'invite', 'access', 'share', 'nonce', 'k'].map(
    (name) => [`https://a.test/get?${name}=T`, 'get?…'],
  ),
  ['https://a.test/get?pdb_id=1cbs&format=cif', 'get?pdb_id=1cbs&format=cif'],
  ['https://a.test/cid/2244/SDF/?record_type=3d', 'SDF/?record_type=3d'],
  ['https://a.test/get?', 'get'],
  // (a name said again is the same)
  ['get?id=1cbs&…', 'get?id=1cbs&…'],
  ['get?…', 'get?…'],
  ['a.test/?…', 'a.test/?…'],
  ['https://a.test/get?%74oken=T', 'get?…'],
  ['https://a.test/get?u=user:PASS@b.test', 'get?…'],
  ['https://a.test/get?u=https%3A%2F%2Fuser%3APASS%40b.test', 'get?…'],
  ['https://a.test/get?h=0123456789abcdef0123456789abcdef', 'get?…'],
  ['https://a.test/get?PASS', 'get?…'],
  ['https://a.test/entry/1cbs?format=cif', '1cbs'],
  ['user:PASS@a.test/?id=T', 'File'],
  ['user:PASS@a.test/1cbs.cif?id=T', '1cbs.cif'],
  ['https://p.test/https://user:PASS@a.test', 'p.test'],
  ['https://p.test/https%3A%2F%2Fuser%3APASS%40a.test%2F1cbs.cif%3Ftoken%3DT', '1cbs.cif'],
  ['data:text/plain,a/PASS', 'pasted data'],
  [' DATA:,PASS', 'pasted data'],
  ['blob:https://a.test/0-1', 'File'],
  ['fixture:big.cif', 'big.cif'],
  ['x/1cbs.cif?y', '1cbs.cif'],
  ['1cbs.cif', '1cbs.cif'],
  ['https://a.test/a%E2%80%AEfic.%E2%80%8Fexe', 'afic.exe'],
  ['https://a.test/pkg@5.0', 'pkg@5.0'],
  ['https://a.test/50%.cif', '50%.cif'],
  ['', 'File'],
  ['https://a.test/x.cif;jsessionid=T', 'x.cif'],
  ['https://a.test/x.cif&token=T', 'x.cif'],
  ['https://a.test/x.cif%2526token%253DT', 'x.cif'],
  ['https://p.test/get/https%253A%252F%252Fa.test%252Fx.cif%253Ftoken%253DT', 'x.cif'],
  ['https://a.test/x.cif%2Ftoken=T', 'x.cif'],
  ['https://a.test/x.cif/token=T', 'x.cif'],
  ['https://a.test/token=T', 'a.test'],
  ['https://a.test/a&b.cif', 'a&b.cif'],
  ['https://a.test/a;b.cif', 'a;b.cif'],
  [`https://a.test/${'x'.repeat(5000)}.cif`, `${'x'.repeat(119)}…`],
])('%s is %s', (location, name) => {
  expect(locationName(location)).toBe(name);
});
