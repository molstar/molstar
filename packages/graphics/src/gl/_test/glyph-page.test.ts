/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { ColorNames } from '@molstar/core/util/color/names';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import {
  clearFontAtlasCache,
  getFontAtlas,
  setCanvasModule,
  turnGlyphPage,
} from '@molstar/graphics/geo/geometry/text/font-atlas';
import { GlyphPageSize } from '@molstar/graphics/geo/geometry/text/glyph-page';
import { Text, TextBackgroundCoord } from '@molstar/graphics/geo/geometry/text/text';
import { TextBuilder } from '@molstar/graphics/geo/geometry/text/text-builder';
import { createRenderObject } from '../render-object.js';
import { createFrame } from '../renderable.js';
import { TextRenderableSchema, TextSchema } from '../renderable/text.js';
import { Renderer } from '../renderer.js';
import { Scene } from '../scene.js';
import { createContext, type WebGLContext } from '../webgl/context.js';
import { getShaderDeclarations } from '../webgl/shader-declarations.js';
import { text_frag } from '../webgl/shader/text.frag.js';
import { text_vert } from '../webgl/shader/text.vert.js';
import type { GLTexture } from '../webgl/texture.js';
import { text_wgsl } from '../webgpu/shader/text.wgsl.js';
import { createGl } from './gl.shim.js';

const { width: Width } = GlyphPageSize;
/** the rows of a shelf at the default quality */
const Line = 405;

/** A canvas whose glyphs are half the font's size wide */
function createCanvas() {
  const context = {
    font: '10px sans-serif',
    measureText(text: string) {
      return { width: (Number(/(\d+)px/.exec(this.font)![1]) / 2) * text.length };
    },
    clearRect() {},
    fillText() {},
    getImageData: (_x: number, _y: number, w: number, h: number) => ({ data: new Uint8ClampedArray(w * h * 4) }),
  };
  return { width: 0, height: 0, getContext: () => context };
}
beforeAll(() => setCanvasModule({ createCanvas }));
beforeEach(() => clearFontAtlasCache());
afterAll(() => {
  setCanvasModule(undefined);
  clearFontAtlasCache();
});

function createLabel(str: string, props: Partial<PD.Values<Text.Params>> = {}) {
  const p = { ...PD.getDefaultValues(Text.Params), ...props };
  const builder = TextBuilder.create(p, 16, 16);
  builder.add(str, 0, 0, 0, 0, 1, 0);
  const values = Text.Utils.createValuesSimple(builder.getText(), p, ColorNames.orange, 1);
  return createRenderObject('text', values, Text.Utils.createRenderableState(p), -1);
}

/** The bytes of the page of glyphs (one channel, its width) given to a texture since it was last asked */
function countUploads(gl: WebGLRenderingContext) {
  let bytes = 0;
  const wrap = (name: 'texImage2D' | 'texSubImage2D', width: number) => {
    const f = gl[name] as (...args: any[]) => any;
    (gl as any)[name] = (...args: any[]) => {
      if (args[6] === gl.LUMINANCE && args[width] === Width && args[8]) bytes += args[8].byteLength;
      return f.apply(gl, args);
    };
  };
  wrap('texImage2D', 3);
  wrap('texSubImage2D', 4);
  return () => {
    const result = bytes;
    bytes = 0;
    return result;
  };
}

function setup() {
  const gl = createGl(32, 32, { preserveDrawingBuffer: true });
  const ctx = createContext(gl);
  const scene = Scene.create(ctx);
  const uploads = countUploads(gl);
  const add = (str: string, props?: Partial<PD.Values<Text.Params>>) => {
    const label = createLabel(str, props);
    scene.add(label);
    scene.commit();
    return label;
  };
  const remove = (...labels: ReturnType<typeof createLabel>[]) => {
    for (const label of labels) scene.remove(label);
    scene.commit();
  };
  return { gl, ctx, scene, uploads, add, remove, shared: ctx.resources.sharedTextures };
}
/** The page's texture in `ctx`, its holders as they were */
function glyphTexture(ctx: WebGLContext) {
  const held = ctx.resources.sharedTextures.acquire(TextSchema.tFont, getFontAtlas({}).texture);
  held.release();
  return held.texture;
}

describe('glyph uploads', () => {
  it('are of the rows written, one texture for every font, none for a label that comes back', () => {
    const { ctx, uploads, add, remove, shared } = setup();
    // the first label: the page as it starts
    const labels = [add('ALA 12 chain')];
    expect(getFontAtlas({}).lineHeight).toBe(Line);
    expect(uploads()).toBe(Width * 512);
    // new glyphs on the same shelf (more than half of so small a page: all of it)
    labels.push(add('GLY 345 B'));
    expect(uploads()).toBe(Width * 512);
    labels.push(add('ALA 12'));
    expect(uploads()).toBe(0);
    // another font: the same texture, grown where the shelf ends
    labels.push(add('10 nm', { fontWeight: 'bold', fontFamily: 'serif' }));
    expect(uploads()).toBe(Width * 1024);
    expect(shared.count).toBe(1);
    expect(glyphTexture(ctx).getByteCount()).toBe(Width * 1024);
    // a glyph more: its shelf's rows, not the page
    labels.push(add('10 pm', { fontWeight: 'bold', fontFamily: 'serif' }));
    expect(uploads()).toBe(Width * Line);
    // all gone, and one back
    remove(...labels);
    expect(shared.count).toBe(1);
    add('ALA 12');
    expect(uploads()).toBe(0);
    expect(shared.count).toBe(1);
    ctx.destroy();
  });

  it('free a kept texture once its page is replaced, and with the context', () => {
    const { gl, ctx, add, remove, shared } = setup();
    const deleted = vi.spyOn(gl, 'deleteTexture');
    const first = add('A');
    const old = (glyphTexture(ctx) as GLTexture).getGLTexture();
    const isDeleted = (texture: WebGLTexture) => deleted.mock.calls.some(([t]) => t === texture);
    remove(first);
    expect(isDeleted(old)).toBe(false);
    turnGlyphPage({});
    // the next text notices
    const second = add('A');
    expect(isDeleted(old)).toBe(true);
    expect(shared.count).toBe(1);

    const current = (glyphTexture(ctx) as GLTexture).getGLTexture();
    // replaced while held: freed with its last text
    turnGlyphPage({});
    const third = add('A');
    expect(shared.count).toBe(2);
    expect(isDeleted(current)).toBe(false);
    remove(second);
    expect(isDeleted(current)).toBe(true);
    remove(third);
    expect(shared.count).toBe(1);
    const last = (glyphTexture(ctx) as GLTexture).getGLTexture();
    ctx.destroy({ doNotForceWebGLContextLoss: true });
    expect(isDeleted(last)).toBe(true);
    expect(shared.count).toBe(0);
  });

  it('are of each context its own, a lost one replaced from the page', () => {
    const a = setup();
    const b = setup();
    a.add('AB');
    b.add('AB');
    expect(a.uploads()).toBe(Width * 512);
    expect(b.uploads()).toBe(Width * 512);
    // new glyphs of one: the other uploads them with its next text
    a.add('CD');
    expect(a.uploads()).toBeGreaterThan(0);
    expect(b.uploads()).toBe(0);
    b.add('CD');
    expect(b.uploads()).toBeGreaterThan(0);
    expect(glyphTexture(a.ctx)).not.toBe(glyphTexture(b.ctx));

    // lost: its objects are gone with it, a new context starts from the CPU's copy, all glyphs in it
    a.ctx.destroy({ lost: true });
    const c = setup();
    c.add('ABCD');
    expect(c.uploads()).toBe(Width * 512);
    // the other context's texture is as it was
    b.add('ABCD');
    expect(b.uploads()).toBe(0);
    b.ctx.destroy();
    c.ctx.destroy();
  });
});

describe('texture coordinates in texels', () => {
  it('are divided by the size of the texture bound, on every backend', () => {
    const webgl2 = getShaderDeclarations(TextRenderableSchema, true, () => undefined);
    expect(webgl2.frag).toContain('vec2 size_tFont() { return vec2(textureSize(tFont, 0)); }');
    expect(text_frag).toContain('texture2D(tFont, vTexCoord / size_tFont())');
    expect(text_wgsl).toContain('sample_tFont(in.vTexCoord / vec2<f32>(textureDimensions(tFont)))');
  });

  it('tell a background from a glyph alike in the shaders and the builder', () => {
    for (const source of [text_vert, text_wgsl]) {
      expect(source).toMatch(
        new RegExp(`texCoord = vec2(<f32>)?\\(${TextBackgroundCoord.toExponential().replace('+', '')}\\);`),
      );
      expect(source).toMatch(/exCoord\.x < 0\.0\) \{ \/\/ indicates background plane/);
    }
    for (const source of [text_frag, text_wgsl]) {
      const threshold = Number(/isBackground = (?:in\.)?vTexCoord\.x < (-[\de]+);/.exec(source)![1]);
      // the marker below it, a glyph's coordinates above it by more than a page however far a pixel reaches
      expect(TextBackgroundCoord).toBeLessThan(threshold);
      expect(threshold).toBeLessThan(-4 * GlyphPageSize.maxHeight);
    }
  });

  it('follow the texture on WebGL1 by a uniform, also of a text whose own values did not change', () => {
    const { gl, ctx, scene, add } = setup();
    const sources: string[] = [];
    vi.spyOn(gl, 'shaderSource').mockImplementation((_, source) => void sources.push(source));
    // every uniform in use, its location its name
    const sizes: number[][] = [];
    vi.spyOn(gl, 'getUniformLocation').mockImplementation((_, name) => name as unknown as WebGLUniformLocation);
    vi.spyOn(gl, 'uniform2fv').mockImplementation((location, value) => {
      if ((location as unknown as string) === 'uFontTexDim') sizes.push(Array.from(value as Float32Array));
    });
    add('A');
    const renderer = Renderer.create(ctx);
    const camera = new Camera({ position: Vec3.create(0, 0, 50) });
    ctx.resources.linkPrograms();
    ctx.resources.finalizePrograms(undefined, true);
    const frag = sources.find((s) => s.includes('size_tFont() {'))!;
    expect(frag).toContain('uniform vec2 uFontTexDim;');
    expect(frag).toContain('vec2 size_tFont() { return uFontTexDim; }');
    expect(frag).not.toContain('textureSize');
    const draw = () => {
      sizes.length = 0;
      renderer.update(camera, scene, createFrame());
      ctx.beginRenderPass('drawing-buffer');
      renderer.renderBlended(scene, camera);
      ctx.endRenderPass();
      return new Set(sizes.map((size) => size.join('x')));
    };
    expect(draw()).toEqual(new Set([`${Width}x512`]));
    // another scene of the context grows the page, by a shelf of another height
    const other = Scene.create(ctx);
    other.add(createLabel('A', { fontQuality: 2 }));
    other.commit();
    expect(draw()).toEqual(new Set([`${Width}x1024`]));
    renderer.dispose();
    ctx.destroy();
  });
});
