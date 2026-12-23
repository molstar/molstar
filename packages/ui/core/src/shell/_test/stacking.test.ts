/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { describe, expect, it } from 'vitest';

// The main area's stacking (shell §3.4), from its stylesheets (jsdom draws no layers): the windows over everything the
// region draws, under a card, a maximized pane and a page.

const Sheets = ['shell', 'windows', 'layers'];
const css = Sheets.map((s) =>
  readFileSync(resolve(process.cwd(), `packages/ui/core/src/shell/${s}.module.css`), 'utf8'),
).join('\n');

/** The `z-index` of the first rule whose selector is exactly `selector` (its own block, not a nested one). */
function z(selector: string): number {
  const at = css.indexOf(`\n${selector} {`);
  expect(at, selector).toBeGreaterThanOrEqual(0);
  const block = css.slice(at, css.indexOf('\n}', at));
  const m = /\n {2}z-index: (\d+);/.exec(block);
  expect(m, selector).not.toBeNull();
  return Number(m![1]);
}

describe('the main area stacking', () => {
  it("the windows over the region's hairlines, splitters and pane marks (a band's divider never over a window)", () => {
    const windows = z('.layer');
    // the divider between panes (a band's over the canvas) and its splitter: under the windows
    for (const s of ['.region [data-dir] > .node + .node::before', '.splitter', '.over'])
      expect(windows, s).toBeGreaterThan(z(s));
    // the active pane's mark: the windows are later in the main area, so an equal z-index is under them
    expect(windows).toBeGreaterThanOrEqual(z('.region[data-panes] [data-pane]::after'));
  });

  it('a card, a maximized pane and a page over the windows', () => {
    const windows = z('.layer');
    expect(z('.card')).toBeGreaterThan(windows);
    expect(z('.page')).toBeGreaterThanOrEqual(z('.card'));
    // later in the main area than the windows: an equal z-index is over them
    expect(z('.maximized')).toBeGreaterThanOrEqual(windows);
  });
});
