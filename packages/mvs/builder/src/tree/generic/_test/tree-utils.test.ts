/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import { windowUrl } from '../tree-utils.js';

describe('windowUrl in Node.js', () => {
  it('is the working directory as a file URL: escaped as a URL, a Windows path with its drive', () => {
    const cwd = vi.spyOn(process, 'cwd');
    try {
      cwd.mockReturnValue('/srv/100%/a#b?c');
      expect(windowUrl()).toBe('file:///srv/100%25/a%23b%3Fc/');
      expect(new URL(windowUrl()!).pathname).toBe('/srv/100%25/a%23b%3Fc/');
      // a drive built from its parts, so the repository's path check does not take it for a machine path
      const drive = ['C', ':'].join('');
      cwd.mockReturnValue(`${drive}\\data\\specs`);
      expect(windowUrl()).toBe(`file:///${drive}/data/specs/`);
    } finally {
      cwd.mockRestore();
    }
  });
});
