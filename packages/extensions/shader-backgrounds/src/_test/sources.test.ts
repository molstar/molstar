/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { DefaultShaderBackgroundPresets, SkyPreset, WavesPreset } from '../presets.js';
import { clearSourceLoads, parseSourceFile, resolveSource } from '../sources.js';
import { getSourceReads, MaxSourceLength, toUserLine, UserLineOffset, wrapSource } from '../wrapper.js';

const presets = DefaultShaderBackgroundPresets;
const noTrack = () => {};

describe('what a background reads', () => {
  it('is the time where it names a time input, the pointer where it names it, comments aside', () => {
    expect(getSourceReads(SkyPreset.glsl)).toEqual({ time: false, pointer: false });
    expect(getSourceReads(WavesPreset.wgsl)).toEqual({ time: true, pointer: false });
    expect(getSourceReads('x = i.frame; y = i . pointerDown;')).toEqual({ time: true, pointer: true });
    expect(getSourceReads('// i.time\n/* i.pointer\n */ x = 1;')).toEqual({ time: false, pointer: false });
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

describe('the sources of a background', () => {
  afterEach(() => clearSourceLoads());

  it("are a preset's by id, the custom code within its cap, or an error", () => {
    expect(resolveSource({ name: 'preset', params: { id: 'sky' } }, presets, noTrack)).toEqual({
      state: 'ready',
      sources: { glsl: SkyPreset.glsl, wgsl: SkyPreset.wgsl },
    });
    const unknown = resolveSource({ name: 'preset', params: { id: 'gone' } }, presets, noTrack);
    expect(unknown.state === 'error' && unknown.message).toMatch(/no preset 'gone'/);
    // an empty language is none
    expect(resolveSource({ name: 'custom', params: { glsl: 'g', wgsl: '  ' } }, presets, noTrack)).toEqual({
      state: 'ready',
      sources: { glsl: 'g', wgsl: undefined },
    });
    expect(resolveSource({ name: 'custom', params: { glsl: '', wgsl: '' } }, presets, noTrack).state).toBe('error');
    const long = resolveSource(
      { name: 'custom', params: { glsl: 'x'.repeat(MaxSourceLength + 1), wgsl: '' } },
      presets,
      noTrack,
    );
    expect(long.state === 'error' && long.message).toMatch(/longer than/);
  });

  it("are a file's by its extension, its JSON, or what it declares", () => {
    expect(parseSourceFile('a/b.glsl?v=1', 'g')).toEqual({ state: 'ready', sources: { glsl: 'g', wgsl: undefined } });
    expect(parseSourceFile('b.wgsl', 'w')).toEqual({ state: 'ready', sources: { glsl: undefined, wgsl: 'w' } });
    expect(parseSourceFile('b.json', '{"glsl": "g", "wgsl": "w"}')).toEqual({
      state: 'ready',
      sources: { glsl: 'g', wgsl: 'w' },
    });
    expect(parseSourceFile('b.json', 'not json').state).toBe('error');
    expect(parseSourceFile('shader', 'fn background(i: BackgroundInput) -> vec4<f32> {}')).toEqual({
      state: 'ready',
      sources: { glsl: undefined, wgsl: 'fn background(i: BackgroundInput) -> vec4<f32> {}' },
    });
    expect(parseSourceFile('shader', 'vec4 background(BackgroundInput i) {}').state).toBe('ready');
  });

  it("are a URL's once loaded: loaded once, the load given to each tracker once, a failure kept", async () => {
    const fetch = vi.fn(async (url: string) =>
      url.endsWith('missing.glsl')
        ? new Response('', { status: 404, statusText: 'Not Found' })
        : new Response('vec4 background(BackgroundInput i) { return vec4(1.0); }'),
    );
    vi.stubGlobal('fetch', fetch);
    const track = vi.fn();
    const source = { name: 'url', params: { url: 'https://example.org/bg.glsl' } } as const;
    expect(resolveSource(source, presets, track)).toEqual({ state: 'loading' });
    expect(resolveSource(source, presets, track)).toEqual({ state: 'loading' });
    expect(track).toHaveBeenCalledTimes(1);
    await track.mock.calls[0][0];
    const loaded = resolveSource(source, presets, track);
    expect(loaded.state === 'ready' && loaded.sources.glsl).toMatch(/background/);
    expect(fetch).toHaveBeenCalledTimes(1);

    const missing = { name: 'url', params: { url: 'https://example.org/missing.glsl' } } as const;
    resolveSource(missing, presets, track);
    await track.mock.calls[1][0];
    const failed = resolveSource(missing, presets, track);
    expect(failed.state === 'error' && failed.message).toMatch(/404/);
    expect(resolveSource({ name: 'url', params: { url: ' ' } }, presets, track).state).toBe('error');
  });
});
