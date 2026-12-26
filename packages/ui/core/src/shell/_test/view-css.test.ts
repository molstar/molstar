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

  it('a view’s own buttons in its header are the size of its ✕: 24 px, a 12 px icon (shell §3.1)', () => {
    const own = rule(view, '.msui-shell-view-header .msui-shell-view-actions button.msui-button-button');
    expect(own).toContain('--msui-button-height: var(--msui-row)');
    expect(own).toContain('--msui-button-icon: var(--msui-icon-sm)');
  });
});

describe('a view’s leading search', () => {
  it('stays at the top while the content scrolls under it, on the view’s surface; the top edge not faded (styles §10)', () => {
    const view = css('shell/_generated/view.module.css.ts');
    const sticky = rule(view, '.msui-shell-view-bodyContent [data-view-toolbar]:first-child:has( > input:first-child)');
    expect(sticky).toContain('position: sticky');
    expect(sticky).toContain('top: 0');
    expect(sticky).toContain('background: var(--msui-surface)');
    const body = rule(
      view,
      '.msui-shell-view-body:has(.msui-shell-view-bodyContent [data-view-toolbar]:first-child > input:first-child) > *',
    );
    expect(body).toContain('animation-name: msui-fade-scroll-bottom');
    // what is brought into view is not under the field
    expect(body).toContain('scroll-padding-top: calc(var(--msui-row) + var(--msui-space-2))');
  });
});
