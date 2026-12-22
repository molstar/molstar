/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { describe, expect, it } from 'vitest';

// What holds the app over a GPU canvas, from the stylesheet (jsdom draws no layers).

const css = readFileSync(resolve(process.cwd(), 'packages/ui/core/src/components/busy/busy.module.css'), 'utf8');

describe('what holds the app over a GPU canvas', () => {
  it('the busy overlay is a compositing layer of its own: a canvas drawing each frame (a video) never paints over it', () => {
    const at = css.indexOf('\n.busy {');
    expect(at).toBeGreaterThanOrEqual(0);
    const block = css.slice(at, css.indexOf('\n}', at));
    expect(block).toMatch(/\n {2}will-change: transform;/);
  });
});
