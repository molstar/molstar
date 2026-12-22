/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A row's rules that the pattern pages (Struct* storybook, Viewer/Design/Patterns) measured in a browser (styles §8.5), held as text: jsdom lays nothing out and evaluates no container query.

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { describe, expect, it } from 'vitest';

const css = (file: string) => readFileSync(path.resolve(import.meta.dirname, '../_generated', file), 'utf8');
const rule = (text: string, selector: string) => {
  const at = text.indexOf(`${selector} {`);
  return at < 0 ? '' : text.slice(at, text.indexOf('\n}', at));
};

describe('row CSS', () => {
  const view = css('row.module.css.ts');

  it('a row that is an item hovers and is picked as a tree row; a row of facts does neither (styles §8.5)', () => {
    const item = rule(
      view,
      '.msui-view-row-row:is([role="option"], [role="checkbox"], [role="menuitemcheckbox"], [role="button"], [tabindex])',
    );
    expect(item).toContain('background: var(--msui-control-hover)');
    expect(view).toMatch(
      /\.msui-view-row-row\[aria-selected="true"\][^{]*\{\s*background: var\(--msui-control-active\);?\s*\}/,
    );
    // Only the selected fill: no accent edge, no box.
    expect(view).not.toMatch(/\.msui-view-row-row\[aria-selected="true"\][^{]*\{[^}]*(accent|outline|border)/);
  });

  it('an expanded row without a picture holds a tile in the media slot, its content centred (styles §8.5)', () => {
    const lg = rule(view, '.msui-view-row-row[data-size="lg"]');
    const at = lg.indexOf('& > [data-media-placeholder] {');
    const tile = at < 0 ? '' : lg.slice(at, lg.indexOf('}', at));
    expect(tile).toContain('width: 100%');
    expect(tile).toContain('height: 100%');
    expect(tile).toContain('background: var(--msui-surface-sunken)');
    expect(tile).toContain('justify-content: center');
  });

  it('a row’s own content is a container, so what is in it can drop parts where it is narrow (styles §8.5)', () => {
    expect(rule(view, '.msui-view-row-rowContent')).toContain('container: msui-row-content / inline-size');
  });

  // Consumers: Measure's measurements and Clipping's cuts (the struct viewer's selection and clipping views).
  it('a row’s options are a well a form level in from the row, a form in it on the section’s value column (styles §8.5)', () => {
    const well = rule(view, '.msui-view-row-rowOptions');
    expect(well).toContain('margin-inline: var(--msui-form-indent) var(--msui-inner)');
    expect(well).toContain('background: var(--msui-surface-sunken)');
    expect(view).toContain('--msui-params-level: 1;');
    expect(view).toContain('margin-inline: calc(-1 * var(--msui-form-indent)) calc(-1 * var(--msui-inner))');
  });
});
