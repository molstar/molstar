/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { fileToDataUri, fileType } from '../file.js';

describe('file', () => {
  it('a picture’s and a sound’s type is by its extension', async () => {
    expect(['a.JPEG', 'b.x.svg', 'c.mp3', 'd.cif', 'png', 'e.constructor'].map(fileType)).toEqual([
      'image/jpeg',
      'image/svg+xml',
      'audio/mpeg',
      undefined,
      undefined,
      undefined,
    ]);
    expect(await fileToDataUri(new File([new Uint8Array([1, 2, 3])], 'a.bin'))).toBe(
      'data:application/octet-stream;base64,AQID',
    );
  });
});
