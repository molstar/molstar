/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { render } from '../../../dom/index.js';
import { styleText } from '../../../styles/registry.js';
import { PinnedHeader } from '../pinned-header.js';

/** The body of a rule in the sheet the modules register. */
const block = (selector: string) => {
  const css = styleText();
  const at = css.indexOf(`${selector} {`);
  return at < 0 ? '' : css.slice(at, css.indexOf('\n}', at));
};

describe('PinnedHeader (shell §3.1)', () => {
  it('the header is outside the scrolling element; the body scrolls under it', () => {
    const container = document.createElement('div');
    document.body.append(container);
    const dispose = render(
      () => (
        <PinnedHeader header={<h3>Body</h3>} label="Inspector">
          <p>a long body</p>
        </PinnedHeader>
      ),
      container,
    );
    const pinned = container.querySelector<HTMLElement>('[data-msui-pinned]')!;
    const header = pinned.querySelector<HTMLElement>('[data-msui-pinned-header]')!;
    const body = pinned.querySelector('p')!;
    expect(header.textContent).toBe('Body');
    expect(pinned.firstElementChild).toBe(header);
    // the scrolling element (the scroll area's viewport) holds the body, never the header
    const viewport = body.closest('.msui-scroll-area-viewport')!;
    expect(viewport).not.toBeNull();
    expect(pinned.contains(viewport)).toBe(true);
    expect(viewport.contains(header)).toBe(false);
    expect(header.contains(body)).toBe(false);
    // its bar in the view's side padding, never over a field's end (styles §8.4)
    expect(body.closest('.msui-scroll-area-root')!.hasAttribute('data-edge')).toBe(true);
    expect(block('.msui-view-blocks-pinnedHeader')).toContain('flex: none');
    expect(block('.msui-view-blocks-pinnedBody')).toContain('min-height: 0');
    dispose();
    container.remove();
  });
});
