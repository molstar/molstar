// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { viewerHostStyle } from '../src/_stories/viewer/Viewer.stories.js';

// The built viewer's stories: a phone-sized story never wider than its pane, so the stage's right edge (its toolbar)
// stays in view at 375 px.

describe("the viewer's stories", () => {
  it('the box is the size played at, capped at the pane', () => {
    expect(viewerHostStyle({ width: '390px', height: '844px' })).toContain('max-width: 100%');
    expect(viewerHostStyle({})).toMatch(/width: 100%;.*max-width: 100%/);
  });
});
