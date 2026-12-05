/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { Texture, TextureType } from '@molstar/graphics/gl/texture';
import { PassTargets } from '../pass-targets.js';
import { colorEncoding, FrameProductTable } from '../products.js';

/** A texture with lazy storage, as the backends' (allocated by `allocate`, freed by `releaseStorage`) */
function fakeTexture(type: TextureType = 'ubyte') {
  let width = 1;
  let height = 1;
  let stored = false;
  const texture = {
    getWidth: () => width,
    getHeight: () => height,
    getDepth: () => 0,
    getByteCount: () => (stored ? width * height * 4 : 0),
    define: (w: number, h: number) => {
      if (w === width && h === height) return;
      (width = w), (height = h), (stored = false);
    },
    getSource: () => ({ kind: 'image-uint8', format: 'rgba', type, filter: 'nearest', data: undefined, mipmap: false }),
    releaseStorage: () => {
      stored = false;
    },
    destroy: () => {},
    allocate: () => {
      stored = true;
    },
  };
  return texture as unknown as Texture & { allocate(): void };
}

function createTargets() {
  const graphics = { resources: { texture: () => fakeTexture() } } as unknown as GraphicsContext;
  return new PassTargets(graphics);
}

describe('FrameProductTable', () => {
  it('holds the products set since the last clear', () => {
    const table = new FrameProductTable();
    const color = fakeTexture();
    const depth = fakeTexture();
    table.clear(3);
    table.set('color', color, 'color', 'premultiplied-rgba8', 0);
    table.set('depth', depth, 'depth', 'depth-float', 0, 2);
    expect(table.frameId).toBe(3);
    expect(table.get('color')).toMatchObject({ texture: color, kind: 'color', frameId: 3 });
    expect(table.get('depth')).toMatchObject({ texture: depth, frameId: 2 });
    expect(table.has('ssao')).toBe(false);

    // the next frame drew no depth: absent, not the last frame's
    table.clear(4);
    table.set('color', color, 'color', 'premultiplied-rgba8', 0);
    expect(table.get('depth')).toBeUndefined();
    const keys: string[] = [];
    table.forEach((_, key) => keys.push(key));
    expect(keys).toEqual(['color']);
  });

  it('compares resources: the textures, their generations and encodings, not the frame', () => {
    const a = new FrameProductTable();
    const b = new FrameProductTable();
    const color = fakeTexture();
    a.clear(1);
    a.set('color', color, 'color', 'premultiplied-rgba8', 5);
    b.copyFrom(a);
    expect(b.sameResources(a)).toBe(true);
    a.clear(2);
    a.set('color', color, 'color', 'premultiplied-rgba8', 5);
    expect(b.sameResources(a)).toBe(true);
    a.set('color', color, 'color', 'premultiplied-rgba8', 6);
    expect(b.sameResources(a)).toBe(false);
    b.copyFrom(a);
    a.set('depth', fakeTexture(), 'depth', 'depth-float', 0);
    expect(b.sameResources(a)).toBe(false);
    a.delete('depth');
    expect(b.sameResources(a)).toBe(true);
  });

  it('names the colour encoding by the texture type', () => {
    expect(colorEncoding(fakeTexture('ubyte'))).toBe('premultiplied-rgba8');
    expect(colorEncoding(fakeTexture('fp16'))).toBe('premultiplied-rgba16f');
    expect(colorEncoding(fakeTexture('float'))).toBe('premultiplied-rgba32f');
  });

  it('names a colour image in linear light (before the output step), never an 8-bit one', () => {
    expect(colorEncoding(fakeTexture('fp16'), true)).toBe('premultiplied-linear-rgba16f');
    expect(colorEncoding(fakeTexture('float'), true)).toBe('premultiplied-linear-rgba32f');
    expect(colorEncoding(fakeTexture('ubyte'), true)).toBe('premultiplied-rgba8');
  });
});

describe('PassTargets.generationOf', () => {
  it('changes where the storage is resized or released, not where it stays', () => {
    const targets = createTargets();
    const texture = targets.texture('image-uint8', 'rgba', 'ubyte', 'nearest') as Texture & { allocate(): void };
    expect(targets.generationOf(texture)).toBe(0);

    texture.define(8, 8);
    const resized = targets.generationOf(texture);
    expect(resized).toBeGreaterThan(0);
    texture.define(8, 8);
    expect(targets.generationOf(texture)).toBe(resized);

    // released without storage: unchanged
    texture.releaseStorage();
    expect(targets.generationOf(texture)).toBe(resized);
    texture.allocate();
    texture.releaseStorage();
    const released = targets.generationOf(texture);
    expect(released).toBeGreaterThan(resized);

    // released by the targets
    texture.allocate();
    targets.releaseAll();
    expect(targets.generationOf(texture)).toBeGreaterThan(released);
  });
});
