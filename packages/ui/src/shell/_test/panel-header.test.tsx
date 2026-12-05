/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The panel chrome as one pattern (shell §3.1): a docked view's header row is a rail item's row, centred
// on the rail's first item (the shared tokens), and a header stays while its body scrolls (`PinnedHeader`). jsdom lays
// nothing out: the rules are read from the generated CSS's text.

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { describe, expect, it } from 'vitest';
import { render } from '../../dom/index.js';
import { PinnedHeader } from '../view-frame.js';

const css = (file: string) => readFileSync(path.resolve(import.meta.dirname, '..', '_generated', file), 'utf8');
const block = (text: string, selector: string) => {
  // a rule of its own (at a line's start), not a selector list's
  const at = text.indexOf(`\n${selector} {`);
  return at < 0 ? '' : text.slice(at, text.indexOf('\n}', at));
};

describe('the panel header beside the rail (shell §3.1)', () => {
  const shell = css('shell.module.css.ts');
  const view = css('view.module.css.ts');

  it('one set of tokens: the rail’s padding above, a row as tall as a rail item, their sum the header', () => {
    for (const selector of ['.msui-shell-shell', '.msui-shell-dock']) {
      const rule = block(shell, selector);
      expect(rule).toContain('--msui-shell-head-inset: var(--msui-surface-pad)');
      expect(rule).toContain('--msui-shell-head-row: var(--msui-shell-button)');
      expect(rule).toContain('--msui-shell-head: calc(var(--msui-shell-head-inset) + var(--msui-shell-head-row))');
    }
    // the rail pads by the same inset and its item is the same row: the item's centre is inset + row / 2
    expect(block(shell, '.msui-shell-rail')).toContain('padding: var(--msui-surface-pad)');
    expect(block(shell, '.msui-shell-railButton')).toContain('height: var(--msui-shell-button)');
  });

  it('the header pads the inset above and centres its row: the title, the actions and ✕ on the rail item’s centre', () => {
    const header = block(view, '.msui-shell-view-header');
    expect(header).toContain('align-items: center');
    const rail = header.slice(header.indexOf('[data-head="rail"]'));
    expect(rail).toContain('box-sizing: border-box');
    expect(rail).toContain('height: var(--msui-shell-head, var(--msui-header))');
    expect(rail).toContain('padding-top: var(--msui-shell-head-inset, 0px)');
  });
});

describe('PinnedHeader (shell §3.1)', () => {
  it('the header is outside the scrolling element; the body scrolls under it', () => {
    const container = document.createElement('div');
    document.body.append(container);
    const dispose = render(
      () => (
        <PinnedHeader header={<h3>Polymer</h3>} label="Inspector">
          <p>a long body</p>
        </PinnedHeader>
      ),
      container,
    );
    const pinned = container.querySelector<HTMLElement>('[data-msui-pinned]')!;
    const header = pinned.querySelector<HTMLElement>('[data-msui-pinned-header]')!;
    const body = pinned.querySelector('p')!;
    expect(header.textContent).toBe('Polymer');
    expect(pinned.firstElementChild).toBe(header);
    // the scrolling element (the scroll area's viewport) holds the body, never the header
    const viewport = body.closest('.msui-scroll-area-viewport')!;
    expect(viewport).not.toBeNull();
    expect(pinned.contains(viewport)).toBe(true);
    expect(viewport.contains(header)).toBe(false);
    expect(header.contains(body)).toBe(false);
    const view = css('view.module.css.ts');
    expect(block(view, '.msui-shell-view-pinnedHeader')).toContain('flex: none');
    expect(block(view, '.msui-shell-view-pinnedBody')).toContain('min-height: 0');
    dispose();
    container.remove();
  });
});
