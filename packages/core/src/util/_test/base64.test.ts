/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { fromBase64, toBase64 } from '../base64.js';

describe('util/base64', () => {
  it('writes RFC 4648 padded text and reads it back', () => {
    const cases: [number[], string][] = [
      [[], ''],
      [[1], 'AQ=='],
      [[1, 2], 'AQI='],
      [[1, 2, 3], 'AQID'],
      [[0, 1, 254, 255], 'AAH+/w=='],
    ];
    for (const [bytes, text] of cases) {
      expect(toBase64(Uint8Array.from(bytes))).toBe(text);
      expect(Array.from(fromBase64(text)!)).toEqual(bytes);
    }
    const big = Uint8Array.from({ length: 100_000 }, (_, i) => (i * 7) & 255);
    expect(fromBase64(toBase64(big))).toEqual(big);
    // (some megabytes, a packed file)
    expect(fromBase64('AAAA'.repeat(3_000_000))?.length).toBe(9_000_000);
  });

  it('reads strictly: padding, no space, the unused bits zero', () => {
    for (const bad of [
      'AQ',
      'AQ=',
      'A Q==',
      'AQ==\n',
      'AR==',
      'AQJ=',
      'A===',
      '-_8=',
      'AQ==AQ==',
      '==',
      '====',
      'A=Q=',
      'AQID\n',
    ])
      expect(fromBase64(bad), bad).toBeUndefined();
  });
});
