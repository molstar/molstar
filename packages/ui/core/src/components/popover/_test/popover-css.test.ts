/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The popover's widths and padding, held as text: jsdom lays nothing out and evaluates no container query.

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { describe, expect, it } from 'vitest';

const css = (file: string) => readFileSync(path.resolve(import.meta.dirname, '../_generated', file), 'utf8');
const rule = (text: string, selector: string) => {
  const at = text.indexOf(`${selector} {`);
  return at < 0 ? '' : text.slice(at, text.indexOf('\n}', at));
};

describe('popover CSS', () => {
  const popover = css('popover.module.css.ts');

  it('covering a view’s column it pads as the view does; with none, it is at least a docked group wide', () => {
    const own = rule(popover, '.msui-popover-popover');
    expect(own).toContain('min-width: min(280px, var(--msui-float-width, 280px))');
    expect(own).toMatch(/\[data-column\] > & \{[^}]*min-width: 0;/);
    expect(rule(popover, '.msui-popover-body')).toMatch(
      /\[data-column\] & \{[^}]*padding-inline: var\(--msui-view-pad, var\(--msui-surface-pad\)\)/,
    );
  });

  it('scrolls by its ScrollArea, never by a bar of the browser’s', () => {
    expect(popover).not.toMatch(/overflow(-y)?: auto/);
  });
});
