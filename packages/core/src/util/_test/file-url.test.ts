/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { fileUrlPath } from '../internal/fs.js';

describe('the path of a file URL', () => {
  it('is the absolute path, a drive without its leading slash, another host a UNC path', () => {
    expect(fileUrlPath('file:///data/a%20b.cif')).toBe('/data/a b.cif');
    expect(fileUrlPath('file:///C:/data/a.cif')).toBe('C:/data/a.cif');
    expect(fileUrlPath('file://server/share/a.cif')).toBe('//server/share/a.cif');
  });

  it('keeps a relative path written after the scheme as written, not as a host', () => {
    expect(fileUrlPath('file://./a.cif')).toBe('./a.cif');
    expect(fileUrlPath('file://../data/a%20b.cif?x=1')).toBe('../data/a b.cif');
  });
});
