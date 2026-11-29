/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { DefaultShaderBackgroundPresets, SkyPreset, WavesPreset } from '../presets.js';
import { getSourceReads, toUserLine, UserLineOffset, wrapSource } from '../wrapper.js';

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
      expect(p.glsl, p.id).toMatch(/vec4 background\(BackgroundInput i\)/);
      expect(p.wgsl, p.id).toMatch(/fn background\(i: BackgroundInput\) -> vec4<f32>/);
      expect(getSourceReads(p.glsl), p.id).toEqual(getSourceReads(p.wgsl));
      expect(p.luminance, p.id).toBeGreaterThanOrEqual(0);
    }
    const reads = Object.fromEntries(DefaultShaderBackgroundPresets.map((p) => [p.id, getSourceReads(p.wgsl)]));
    // still ones draw once, the spotlight on pointer moves only
    expect(reads).toEqual({
      sky: { time: false, pointer: false },
      stars: { time: true, pointer: false },
      clouds: { time: true, pointer: false },
      aurora: { time: true, pointer: false },
      spotlight: { time: false, pointer: true },
      waves: { time: true, pointer: false },
    });
  });
});

describe('the wrapper', () => {
  it("puts the user's code after its declarations, its lines counted out of the errors", () => {
    for (const language of ['glsl', 'wgsl'] as const) {
      const code = 'line one\nline two';
      const lines = wrapSource(language, code).split('\n');
      expect(lines[UserLineOffset[language]]).toBe('line one');
      // an error's line in the wrapped source, as the program's status gives it (1-based)
      expect(toUserLine(language, UserLineOffset[language] + 2, 2)).toBe(2);
      expect(toUserLine(language, UserLineOffset[language], 2)).toBeUndefined();
      expect(toUserLine(language, UserLineOffset[language] + 3, 2)).toBeUndefined();
      expect(toUserLine(language, undefined, 2)).toBeUndefined();
    }
    expect(wrapSource('glsl', 'x')).toContain('background(i)');
    expect(wrapSource('wgsl', 'x')).toContain('@fragment');
    // the colour alone, for a target of its own: the scene not read
    for (const language of ['glsl', 'wgsl'] as const) {
      expect(wrapSource(language, 'x')).toContain('tColor');
      expect(wrapSource(language, 'x', false)).not.toContain('tColor');
    }
  });
});
