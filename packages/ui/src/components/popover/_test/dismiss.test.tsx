/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { render } from '../../../dom/index.js';
import { dismissable } from '../dismiss.js';

afterEach(() => {
  document.body.innerHTML = '';
});

function layerIn(host: HTMLElement, close: () => void) {
  const el = document.createElement('div');
  host.append(el);
  render(() => {
    dismissable({ layer: () => el, close });
    return document.createComment('');
  }, host);
  return el;
}

describe('dismissable', () => {
  it('a layer whose element is gone releases itself: its Escape goes on to the next handler', () => {
    const host = document.createElement('div');
    document.body.append(host);
    const close = vi.fn();
    const el = layerIn(host, close);
    const seen = vi.fn();
    document.addEventListener('keydown', seen);
    el.remove();
    // the focus is lost (on the body): the layer would claim the key
    document.body.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }));
    document.removeEventListener('keydown', seen);
    expect(close).not.toHaveBeenCalled();
    expect(seen).toHaveBeenCalledTimes(1);
    expect(seen.mock.calls[0][0].defaultPrevented).toBe(false);
  });

  it('a layer whose element is connected takes the Escape', () => {
    const host = document.createElement('div');
    document.body.append(host);
    const close = vi.fn();
    const el = layerIn(host, close);
    el.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }));
    expect(close).toHaveBeenCalledWith('escape');
  });
});
