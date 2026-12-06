/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { createShaderBackgroundEffect } from '../effect.js';
import { checkBackgroundParams, paramsSchema } from '../params.js';
import { getPresetCode } from '../preset-code.js';
import { DefaultShaderBackgroundPresets, SkyPreset, WavesPreset } from '../presets.js';
import { getSourceReads, toUserLine, userLineOffset, wrapSource } from '../wrapper.js';

describe('what a background reads', () => {
  it('is the time where it names a time input, the pointer where it names it, comments aside', () => {
    expect(getSourceReads(SkyPreset.glsl)).toEqual({ time: false, pointer: false });
    expect(getSourceReads(WavesPreset.wgsl)).toEqual({ time: true, pointer: false });
    expect(getSourceReads('x = i.frame; y = i . pointerDown;')).toEqual({ time: true, pointer: true });
    expect(getSourceReads('// i.time\n/* i.pointer\n */ x = 1;')).toEqual({ time: false, pointer: false });
    // a comment's opener inside another comment is the other's: `//` in a block, `/*` after `//`
    expect(getSourceReads('/* see // */ x = i.time;')).toEqual({ time: true, pointer: false });
    expect(getSourceReads('// a /* b\nx = i.pointer; // */')).toEqual({ time: false, pointer: true });
    // a name of its own is not an input
    expect(getSourceReads('float timeScale = 1.0; vec2 pointerish;')).toEqual({ time: false, pointer: false });
  });
});

describe('the presets', () => {
  it('each have both languages and an id of their own, reading the same inputs in both', () => {
    const ids = DefaultShaderBackgroundPresets.map((p) => p.id);
    expect(new Set(ids).size).toBe(ids.length);
    expect(ids[0]).toBe('sky');
    for (const p of DefaultShaderBackgroundPresets) {
      // both registered by their program modules (a build of one backend stubs the other's)
      expect(p.glsl, p.id).toBe(getPresetCode(p.id, 'glsl'));
      expect(p.wgsl, p.id).toBe(getPresetCode(p.id, 'wgsl'));
      const glsl = p.glsl!;
      const wgsl = p.wgsl!;
      expect(glsl, p.id).toMatch(/vec4 background\(BackgroundInput i\)/);
      expect(wgsl, p.id).toMatch(/fn background\(i: BackgroundInput\) -> vec4<f32>/);
      expect(getSourceReads(glsl), p.id).toEqual(getSourceReads(wgsl));
      const luminance = typeof p.luminance === 'function' ? p.luminance({}) : p.luminance;
      expect(luminance, p.id).toBeGreaterThanOrEqual(0);
      // its params usable, each read by both languages' code, no other read
      expect(checkBackgroundParams(p.params), p.id).toBeUndefined();
      const names = Object.keys(p.params ?? {}).sort();
      const read = (code: string) => [...new Set([...code.matchAll(/i\.params\.(\w+)/g)].map((m) => m[1]))].sort();
      expect(read(glsl), p.id).toEqual(names);
      expect(read(wgsl), p.id).toEqual(names);
    }
    const reads = Object.fromEntries(DefaultShaderBackgroundPresets.map((p) => [p.id, getSourceReads(p.wgsl!)]));
    // still ones draw once, the spotlight on pointer moves only
    expect(reads).toEqual({
      sky: { time: false, pointer: false },
      stars: { time: true, pointer: false },
      clouds: { time: true, pointer: false },
      spotlight: { time: false, pointer: true },
      waves: { time: true, pointer: false },
      cell: { time: true, pointer: true },
      tissue: { time: true, pointer: true },
      blood: { time: true, pointer: true },
    });
  });
});

describe('the wrapper', () => {
  it("puts the user's code after its declarations, its lines counted out of the errors", () => {
    for (const language of ['glsl', 'wgsl'] as const) {
      for (const params of [undefined, SkyPreset.params]) {
        const code = 'line one\nline two';
        const offset = userLineOffset(language, params);
        const lines = wrapSource(language, code, true, params).split('\n');
        expect(lines[offset]).toBe('line one');
        // an error's line in the wrapped source, as the program's status gives it (1-based)
        expect(toUserLine(offset, offset + 2, 2)).toBe(2);
        expect(toUserLine(offset, offset, 2)).toBeUndefined();
        expect(toUserLine(offset, offset + 3, 2)).toBeUndefined();
        expect(toUserLine(offset, undefined, 2)).toBeUndefined();
      }
      // the params' struct before the input: more lines before the code
      expect(userLineOffset(language, SkyPreset.params)).toBeGreaterThan(userLineOffset(language));
    }
    expect(wrapSource('glsl', 'x')).toContain('background(i)');
    expect(wrapSource('wgsl', 'x')).toContain('@fragment');
    // the colour alone, for a target of its own: the scene not read
    for (const language of ['glsl', 'wgsl'] as const) {
      expect(wrapSource(language, 'x')).toMatch(/\btColor\b/);
      expect(wrapSource(language, 'x', false)).not.toMatch(/\btColor\b/);
    }
  });

  it('gives the code its params as i.params, from a uniform each; nothing of them where there are none', () => {
    const params = { scale: PD.Numeric(1), tint: PD.Color(0xff0000 as any), on: PD.Boolean(true) };
    const glsl = wrapSource('glsl', 'x', true, params);
    expect(glsl).toContain('struct BackgroundParams {\n    float scale;\n    vec3 tint;\n    bool on;\n};');
    expect(glsl).toContain('    BackgroundParams params;\n};');
    expect(glsl).toContain('    i.params.tint = uBgParam_tint;');
    const wgsl = wrapSource('wgsl', 'x', false, params);
    expect(wgsl).toContain('struct BackgroundParams {\n    scale: f32,\n    tint: vec3<f32>,\n    on: bool,\n};');
    expect(wgsl).toContain('    params: BackgroundParams,\n};');
    expect(wgsl).toContain('    i.params.on = uObject.uBgParam_on != 0u;');
    expect(wgsl).toContain('    i.params.scale = uObject.uBgParam_scale;');
    expect(Object.keys(paramsSchema(params))).toEqual(['uBgParam_scale', 'uBgParam_tint', 'uBgParam_on']);
    for (const language of ['glsl', 'wgsl'] as const) {
      const plain = wrapSource(language, 'x');
      expect(plain).not.toContain('BackgroundParams');
      expect(plain).not.toContain('#params');
    }
  });

  it('rejects params a shader cannot read: another kind, a name not an identifier or of the wrapper', () => {
    expect(checkBackgroundParams({ mode: PD.Select('a', [['a', 'A']]) })).toMatch(/'mode' is of a kind/);
    expect(checkBackgroundParams({ 'two words': PD.Numeric(1) })).toMatch(/'two words' is not a name/);
    expect(checkBackgroundParams({ bgTime: PD.Numeric(1) })).toMatch(/'bgTime' is not a name/);
    // a word either language keeps for itself
    for (const name of ['float', 'target', 'fn', 'loop', 'sampler']) {
      expect(checkBackgroundParams({ [name]: PD.Numeric(1) }), name).toMatch(/is not a name/);
    }
    const bad = { ...SkyPreset, id: 'bad', params: { mode: PD.Text('') as any } };
    expect(() => createShaderBackgroundEffect([bad])).toThrow(
      "Shader background preset 'bad': the param 'mode' is of a kind",
    );
  });
});
