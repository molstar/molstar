// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin } from '@molstar/struct-plugin';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { DefaultStructViewerSpec } from '../index.js';
import { defaultPlugin, mountViewer } from './fixture.js';

// The status mark (viewer › Home, Help): the spec's `badge` shows beside Home's wordmark, none when the spec has none.

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await defaultPlugin();
});
afterAll(() => plugin.dispose());

describe('the status badge (viewerSpec.badge)', () => {
  it('shows beside the name when the spec says so', async () => {
    const m = await mountViewer(plugin, { ...DefaultStructViewerSpec(), badge: 'Beta' });
    const badge = m.el.querySelector('[data-struct-badge]');
    expect(badge?.textContent).toBe('Beta');
    await m.close();
  });

  it('is not drawn by the default spec', async () => {
    const m = await mountViewer(plugin);
    expect(m.el.querySelector('[data-struct-badge]')).toBeNull();
    await m.close();
  });
});
