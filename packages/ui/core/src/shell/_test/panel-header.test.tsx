/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The panel chrome as one pattern (shell §3.1): a docked view's header row is a rail item's row, centred
// on the rail's first item (the shared tokens). jsdom lays nothing out: the rules are read from the generated CSS's text.

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { describe, expect, it } from 'vitest';

const css = (file: string) => readFileSync(path.resolve(import.meta.dirname, '..', '_generated', file), 'utf8');
const block = (text: string, selector: string) => {
  // a rule of its own (at a line's start), not a selector list's
  const at = text.indexOf(`\n${selector} {`);
  return at < 0 ? '' : text.slice(at, text.indexOf('\n}', at));
};

describe('the panel header beside the rail (shell §3.1)', () => {
  const shell = css('shell.module.css.ts');
  const view = css('view.module.css.ts');
  const card = css('../../components/card/_generated/card.module.css.ts');

  it('one set of tokens: the rail’s padding above, a row as tall as a rail item, their sum the header', () => {
    for (const selector of ['.msui-shell-shell', '.msui-shell-dock']) {
      const rule = block(shell, selector);
      expect(rule).toContain('--msui-shell-head-inset: var(--msui-surface-pad)');
      expect(rule).toContain('--msui-shell-head-row: var(--msui-shell-button)');
      expect(rule).toContain('--msui-shell-head: calc(var(--msui-shell-head-inset) + var(--msui-shell-head-row))');
    }
    // the rail pads by the same inset and its item is the same row: the item's centre is inset + row / 2
    expect(block(css('rail.module.css.ts'), '.msui-shell-rail-rail')).toContain('padding: var(--msui-surface-pad)');
    expect(block(shell, '.msui-shell-railButton')).toContain('height: var(--msui-shell-button)');
  });

  it('the header pads the inset above and centres its row: the title, the actions and ✕ on the rail item’s centre', () => {
    const header = block(view, '.msui-shell-view-header');
    // its row is a card's header's (card §1)
    expect(block(card, '.msui-card-header')).toContain('align-items: center');
    const rail = header.slice(header.indexOf('[data-head="rail"]'));
    expect(rail).toContain('box-sizing: border-box');
    expect(rail).toContain('height: var(--msui-shell-head, var(--msui-header))');
    expect(rail).toContain('padding-top: var(--msui-shell-head-inset, 0px)');
  });
});
