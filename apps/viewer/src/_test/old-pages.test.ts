/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @vitest-environment jsdom

import { readdirSync, readFileSync } from 'node:fs';
import { join } from 'node:path';
import { PluginConfig } from '@molstar/engine/config';
import { getGraphicsBackends } from '@molstar/engine/util/graphics-backends';
import { VideoExport } from '@molstar/video-export-extension';
import { ExtensionMap } from '@molstar/viewer-v5/extensions';
import { lib } from '@molstar/viewer-v5/lib';
import { createViewerSpec } from '@molstar/viewer-v5/plugin-spec';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';

// Pages written for 5.x load `molstar@latest`, and get this Viewer: what they pass still works, or says it does not.

// prettier-ignore
const ConfigOf5 =
  `General: IsBusyTimeoutMs DisableAntialiasing DisablePreserveDrawingBuffer PixelScale PickScale Transparency
  PreferWebGl1 AllowMajorPerformanceCaveat PowerPreference ResolutionMode
State: DefaultServer CurrentServer HistoryCapacity
VolumeStreaming: Enabled DefaultServer CanStream EmdbHeaderServer
Viewport: ShowReset ShowExpand ShowToggleFullscreen ShowControls ShowSettings ShowSelectionMode ShowAnimation
  ShowTrajectoryControls ShowScreenshotControls ShowIllumination ShowXR
Download: DefaultPdbProvider DefaultEmdbProvider
Structure: SizeThresholds DefaultRepresentationPreset DefaultRepresentationPresetParams SaccharideCompIdMapType
Background: Styles`
    .split(/\n(?=\w)/)
    .flatMap((l) =>
      l
        .split(':')[1]
        .trim()
        .split(/\s+/)
        .map((n) => `${l.split(':')[0]}.${n}`),
    );

describe('a page of 5.x', () => {
  let warn: ReturnType<typeof vi.spyOn>;
  beforeEach(() => {
    warn = vi.spyOn(console, 'warn').mockImplementation(() => {});
  });
  afterEach(() => warn.mockRestore());

  const backends = (options: object) =>
    createViewerSpec(options).config?.find(([item]) => item === PluginConfig.General.GraphicsBackends)?.[1];
  const videos = (options: object) =>
    createViewerSpec(options).behaviors.filter((b) => b.transformer === VideoExport).length;

  it('gets WebGL 1 for `preferWebgl1`, unless it names a `graphicsBackend`', () => {
    expect(backends({ preferWebgl1: true })).toEqual(getGraphicsBackends('webgl1'));
    expect(backends({ preferWebgl1: true, graphicsBackend: 'webgl2' })).toEqual(getGraphicsBackends('webgl2'));
    for (const preferWebgl1 of [false, undefined])
      expect(backends({ preferWebgl1 })).toEqual(getGraphicsBackends('auto'));
    expect(warn).not.toHaveBeenCalled();
  });

  it('gets WebGL 1 for 5.x’s `PluginConfig.General.PreferWebGl1`, which its global still has', () => {
    const { PreferWebGl1 } = lib.plugin.PluginConfig.General;
    expect(PreferWebGl1).toBeTruthy();
    expect(backends({ config: [[PreferWebGl1, true]] })).toEqual(getGraphicsBackends('webgl1'));
    expect(backends({ config: [[PreferWebGl1, false]] })).toEqual(getGraphicsBackends('auto'));
    expect(backends({ graphicsBackend: 'webgl2', config: [[PreferWebGl1, true]] })).toEqual(
      getGraphicsBackends('webgl2'),
    );
  });

  it('has every `PluginConfig` item of 5.14', () => {
    const names = Object.entries(lib.plugin.PluginConfig).flatMap(([group, items]) =>
      typeof items === 'object' ? Object.keys(items).map((n) => `${group}.${n}`) : [],
    );
    expect(ConfigOf5.filter((n) => !names.includes(n))).toEqual([]);
  });

  it('gets the video export by its old name, once', () => {
    expect(ExtensionMap['mp4-export']).toBe(ExtensionMap['video-export']);
    expect(videos({ extensions: ['mp4-export'] })).toBe(1);
    expect(videos({ extensions: ['mp4-export', 'video-export'] })).toBe(1);
    expect(videos({})).toBe(1);
    for (const name of ['mp4-export', 'video-export']) expect(videos({ disabledExtensions: [name] })).toBe(0);
    expect(warn).not.toHaveBeenCalled();
  });

  it('opens without an extension that does not exist, and is told so', () => {
    expect(videos({ extensions: ['cellpack', 'toString', 'video-export'] })).toBe(1);
    expect(warn.mock.calls.map(([m]: unknown[]) => m)).toEqual([
      expect.stringContaining("no extension 'cellpack', 'toString'"),
    ]);
    expect(String(warn.mock.calls[0][0])).toContain('mvs, ');
  });

  it('gets the `pickPadding` its address asks for', () => {
    expect(createViewerSpec({ pickPadding: 1 }).canvas3d?.pickPadding).toBe(1);
    expect(createViewerSpec({}).canvas3d ?? {}).not.toHaveProperty('pickPadding');
  });

  it('is told of an option that does nothing', () => {
    createViewerSpec({ layoutShowSequnce: true, notSet: undefined } as object);
    expect(warn.mock.calls.map(([m]: unknown[]) => m)).toEqual([expect.stringContaining("'layoutShowSequnce'")]);
  });

  it('finds the example files at the addresses it knows', () => {
    const at = (path: string) => join(import.meta.dirname, '../../../..', path);
    const files = readdirSync(at('data/examples/mvs/'));
    expect(files.length).toBeGreaterThan(6);
    for (const f of files)
      expect(readFileSync(at(`examples/mvs/${f}`)).equals(readFileSync(at(`data/examples/mvs/${f}`))), f).toBe(true);
  });
});
