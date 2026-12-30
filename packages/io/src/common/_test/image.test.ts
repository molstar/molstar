/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import { decodeImage, decodeImageBitmap } from '../image.js';

// The browser's image decoder: none in Node, refused there by the image's name (a reader takes a decoder of its own)

describe('decodeImage', () => {
  it('refuses outside a browser, naming the image (Node has no decoder)', async () => {
    const bytes = new Uint8Array(4);
    await expect(decodeImage(bytes, { type: 'image/webp', name: 'sh0.webp' })).rejects.toThrow(
      "decoding the image 'sh0.webp' needs a browser",
    );
    expect(() => decodeImageBitmap(bytes, 'image/png', 'a.png')).toThrow("decoding the image 'a.png' needs a browser");
  });

  it('reads on with another context once its own is lost', async () => {
    // (a browser ends the oldest of a page's contexts where there are many)
    const contexts: { isLost: boolean }[] = [];
    const createContext = () => {
      const context = { isLost: false };
      contexts.push(context);
      const known: Record<string, unknown> = {
        isContextLost: () => context.isLost,
        getParameter: () => (context.isLost ? null : 4096),
      };
      return new Proxy(known, { get: (target, name: string) => target[name] ?? (() => {}) });
    };
    vi.stubGlobal(
      'OffscreenCanvas',
      class {
        getContext = createContext;
      },
    );
    vi.stubGlobal('createImageBitmap', async () => ({ width: 2, height: 3, close: () => {} }));
    const read = () => decodeImage(new Uint8Array(4), { type: 'image/png', name: 'a.png' });
    expect(await read()).toMatchObject({ width: 2, height: 3 });
    await read();
    expect(contexts.length).toBe(1);
    contexts[0].isLost = true;
    expect(await read()).toMatchObject({ width: 2, height: 3 });
    expect(contexts.length).toBe(2);
  });
});
