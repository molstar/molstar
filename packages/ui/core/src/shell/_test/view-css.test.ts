/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The view frame's and its neighbours' CSS rules that the pattern pages (Struct* storybook, Viewer/Design/Patterns)
// measured in a browser, held here as text: jsdom lays nothing out (styles §8.2, §8.5; shell §3.1).

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { describe, expect, it } from 'vitest';

const css = (file: string) => readFileSync(path.resolve(import.meta.dirname, '..', '..', file), 'utf8');
const rule = (text: string, selector: string) => {
  const at = text.indexOf(`${selector} {`);
  return at < 0 ? '' : text.slice(at, text.indexOf('\n}', at));
};

describe('view CSS', () => {
  const view = css('shell/_generated/view.module.css.ts');

  it('a list that fills a view reaches through the view’s padding: its viewport ends on the frame’s edge (shell §3.1)', () => {
    expect(rule(view, '.msui-shell-view-frame')).toContain('--msui-scroll-edge: var(--msui-view-pad)');
  });

  it('a row that is an item hovers and is picked as a tree row; a row of facts does neither (styles §8.5)', () => {
    const item = rule(
      view,
      '.msui-shell-view-row:is([role="option"], [role="checkbox"], [role="menuitemcheckbox"], [role="button"], [tabindex])',
    );
    expect(item).toContain('background: var(--msui-control-hover)');
    expect(view).toMatch(
      /\.msui-shell-view-row\[aria-selected="true"\][^{]*\{\s*background: var\(--msui-control-active\);?\s*\}/,
    );
    // Only the selected fill: no accent edge, no box.
    expect(view).not.toMatch(/\.msui-shell-view-row\[aria-selected="true"\][^{]*\{[^}]*(accent|outline|border)/);
  });

  it('an expanded row without a picture holds a tile in the media slot, its content centred (styles §8.5)', () => {
    const lg = rule(view, '.msui-shell-view-row[data-size="lg"]');
    const at = lg.indexOf('& > [data-media-placeholder] {');
    const tile = at < 0 ? '' : lg.slice(at, lg.indexOf('}', at));
    expect(tile).toContain('width: 100%');
    expect(tile).toContain('height: 100%');
    expect(tile).toContain('background: var(--msui-surface-sunken)');
    expect(tile).toContain('justify-content: center');
  });

  it('a row’s own content is a container, so what is in it can drop parts where it is narrow (styles §8.5)', () => {
    expect(rule(view, '.msui-shell-view-rowContent')).toContain('container: msui-row-content / inline-size');
  });
});

describe('a view’s leading search', () => {
  it('stays at the top while the content scrolls under it, on the view’s surface; the top edge not faded (styles §10)', () => {
    const view = css('shell/_generated/view.module.css.ts');
    const sticky = rule(view, '.msui-shell-view-bodyContent .msui-shell-view-toolbar:first-child:has( > input)');
    expect(sticky).toContain('position: sticky');
    expect(sticky).toContain('top: 0');
    expect(sticky).toContain('background: var(--msui-surface)');
    expect(view).toMatch(
      /\.msui-shell-view-body:has\(\.msui-shell-view-bodyContent \.msui-shell-view-toolbar:first-child > input:first-child\) > \* \{\s*animation-name: msui-fade-scroll-bottom/,
    );
  });
});

describe('popover CSS', () => {
  const popover = css('components/popover/_generated/popover.module.css.ts');

  it('covering a view’s column it pads as the view does; with none, it is at least a docked group wide', () => {
    const own = rule(popover, '.msui-popover-popover');
    expect(own).toContain('min-width: min(280px, 100vw - 16px)');
    expect(own).toMatch(
      /\[data-column\] > & \{[^}]*min-width: 0;[^}]*padding-inline: var\(--msui-view-pad, var\(--msui-surface-pad\)\)/,
    );
  });
});

describe('playback CSS', () => {
  const playback = css('components/playback/_generated/playback.module.css.ts');

  it('in a narrow row the scrubber shrinks, then the name and the position go before play is cut', () => {
    expect(rule(playback, '.msui-playback-scrubber')).toMatch(/flex: (1 1 )?96px;/);
    expect(playback).toMatch(
      /@container msui-row-content \(width < 200px\) \{\s*\.msui-playback-bar > \.msui-playback-label \{\s*display: none/,
    );
    expect(playback).toMatch(
      /@container msui-row-content \(width < 150px\) \{\s*\.msui-playback-bar > \.msui-playback-counter \{\s*display: none/,
    );
  });

  // Consumers: Measure's measurements and Clipping's cuts (the struct viewer's selection and clipping views).
  it('a row’s options are a well a form level in from the row, a form in it on the section’s value column (styles §8.5)', () => {
    const view = css('shell/_generated/view.module.css.ts');
    const well = rule(view, '.msui-shell-view-rowOptions');
    expect(well).toContain('margin-inline: var(--msui-form-indent) var(--msui-inner)');
    expect(well).toContain('background: var(--msui-surface-sunken)');
    expect(view).toContain('--msui-params-level: 1;');
    expect(view).toContain('margin-inline: calc(-1 * var(--msui-form-indent)) calc(-1 * var(--msui-inner))');
  });
});
