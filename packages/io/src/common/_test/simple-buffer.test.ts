/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { FileHandle } from '../file-handle.js';
import { SimpleBuffer } from '../simple-buffer.js';

// A view that starts inside its buffer (a file held in a zip's unzipped bytes) is read as its own bytes, not its
// buffer's from 0.
describe('SimpleBuffer over a view inside a larger buffer', () => {
  const whole = new Uint8Array([9, 9, 9, 9, 1, 2, 0, 3, 0, 0, 0]);
  const view = whole.subarray(4);

  it('reads at the view’s offsets', () => {
    const b = SimpleBuffer.fromUint8Array(view);
    expect(b.readUInt8(0)).toBe(1);
    expect(b.readUInt16LE(3)).toBe(3);
    expect(b.readInt32LE(3)).toBe(3);
  });

  it('a file handle over it reads the view’s bytes', async () => {
    const file = FileHandle.fromBuffer(SimpleBuffer.fromUint8Array(view), 'v');
    const { buffer, bytesRead } = await file.readBuffer(1, 3);
    expect(bytesRead).toBe(3);
    expect([buffer.readUInt8(0), buffer.readUInt8(1), buffer.readUInt8(2)]).toEqual([2, 0, 3]);
  });
});
