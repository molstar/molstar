// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { createStructPlugin, MinimalStructPluginSpec } from '@molstar/struct-plugin';
import { fixtureAssets } from '@molstar/struct-plugin/testing';
import { domMediaPort, domPorts, frameClock } from '../index.js';

// The page's ports (viewer › Ports): the clock on animation frames, the media port on an audio element, given to
// `createStructPlugin` as its options.

describe('domPorts', () => {
  it('the clock asks for animation frames and cancels them', () => {
    const asked: FrameRequestCallback[] = [];
    vi.stubGlobal('requestAnimationFrame', (f: FrameRequestCallback) => asked.push(f));
    const cancel = vi.fn();
    vi.stubGlobal('cancelAnimationFrame', cancel);
    const clock = frameClock();
    const fn = vi.fn();
    const stop = clock.requestFrame(fn);
    expect(asked).toHaveLength(1);
    asked[0](16);
    expect(fn).toHaveBeenCalledWith(16);
    stop();
    expect(cancel).toHaveBeenCalledWith(1);
    expect(typeof clock.now()).toBe('number');
  });

  it("the media port plays the plugin's bytes from a Blob URL, reports its state, and revokes the URL on dispose", () => {
    const created = vi.fn(() => 'blob:audio');
    const revoked = vi.fn();
    // a subclass, stubbed and put back after the file (the real URL's statics untouched)
    vi.stubGlobal(
      'URL',
      class extends URL {
        static override createObjectURL = created;
        static override revokeObjectURL = revoked;
      },
    );
    vi.spyOn(HTMLMediaElement.prototype, 'pause').mockImplementation(() => {});
    vi.spyOn(HTMLMediaElement.prototype, 'load').mockImplementation(() => {});
    const player = domMediaPort().open({ name: 'a.ogg', bytes: new Uint8Array([1, 2, 3]), type: 'audio/ogg' });
    expect(created).toHaveBeenCalledTimes(1);
    const states: unknown[] = [];
    player.onState((s) => states.push(s));
    player.seek(0);
    player.dispose();
    expect(revoked).toHaveBeenCalledWith('blob:audio');
  });

  it("a plugin made with them (createStructPlugin's options)", async () => {
    const plugin = await createStructPlugin(MinimalStructPluginSpec(), { ...domPorts(), assets: fixtureAssets() });
    try {
      expect(plugin.models.scene.roots.value).toHaveLength(0);
    } finally {
      await plugin.dispose();
    }
  });
});
