/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a playback row drops where it is narrow, held as text: jsdom lays nothing out and evaluates no container query.

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { describe, expect, it } from 'vitest';

const css = (file: string) => readFileSync(path.resolve(import.meta.dirname, '../_generated', file), 'utf8');
const rule = (text: string, selector: string) => {
  const at = text.indexOf(`${selector} {`);
  return at < 0 ? '' : text.slice(at, text.indexOf('\n}', at));
};

describe('playback CSS', () => {
  const playback = css('playback.module.css.ts');
  const scrubber = css('scrubber.module.css.ts');

  it('in a narrow row the scrubber shrinks, then the name and the position go before play is cut', () => {
    expect(rule(scrubber, '.msui-playback-scrubber-range')).toMatch(/flex: (1 1 )?96px;/);
    expect(playback).toMatch(
      /@container msui-row-content \(width < 200px\) \{\s*\.msui-playback-bar > \.msui-playback-label \{\s*display: none/,
    );
    expect(playback).toMatch(
      /@container msui-row-content \(width < 150px\) \{\s*\.msui-playback-bar > \.msui-playback-counter \{\s*display: none/,
    );
  });

  it('a row is a header high, and as high as the row it is in inside a view’s row (nothing cut)', () => {
    const row = readFileSync(path.resolve(import.meta.dirname, '../../view/_generated/row.module.css.ts'), 'utf8');
    expect(rule(playback, '.msui-playback-bar')).toContain('height: var(--msui-bar-height, var(--msui-header))');
    expect(rule(row, '.msui-view-row-rowContent')).toContain('--msui-bar-height: 100%');
  });
});
