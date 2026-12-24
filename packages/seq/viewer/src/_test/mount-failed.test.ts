// @vitest-environment jsdom
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { DefaultSeqViewerSpec } from '../default-spec.js';
import { mountCanvas } from '../mount.js';
import { createSeqViewer, type SeqViewer } from '../viewer.js';

// A mount that fails (_spec/behaviors.md "Input", the mount): a page whose canvas has no 2D context (jsdom's) throws at
// the backend, before anything listens or observes, so nothing is left behind: no container, no theme observer that a
// later file's theme switch would wake.

let viewer: SeqViewer | undefined;
afterEach(() => {
  viewer?.retire();
  viewer = undefined;
  document.documentElement.removeAttribute('data-msui-theme');
});

describe('a mount that fails', () => {
  it('leaves no container and no theme observer: a later theme switch reads nothing', async () => {
    viewer = createSeqViewer({ ...DefaultSeqViewerSpec(), ui: undefined });
    vi.spyOn(HTMLCanvasElement.prototype, 'getContext').mockReturnValue(null);
    const target = document.createElement('div');
    document.body.append(target);
    expect(() => mountCanvas(viewer!, target)).toThrow();
    expect(target.childElementCount).toBe(0);
    const read = vi.spyOn(viewer, 'setTokens');
    document.documentElement.setAttribute('data-msui-theme', 'dark');
    await new Promise((r) => setTimeout(r, 0));
    expect(read).not.toHaveBeenCalled();
    target.remove();
  });
});
