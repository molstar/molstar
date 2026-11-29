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

  it('Escape wherever the focus is closes the topmost layer only, the focus back on its anchor', () => {
    const host = document.createElement('div');
    const panel = document.createElement('button');
    const anchorA = document.createElement('button');
    const anchorB = document.createElement('button');
    document.body.append(panel, anchorA, anchorB, host);
    const a = document.createElement('div');
    const b = document.createElement('div');
    const inB = document.createElement('button');
    b.append(inB);
    host.append(a, b);
    const closeA = vi.fn();
    const closeB = vi.fn();
    render(() => {
      dismissable({ layer: () => a, anchor: anchorA, close: closeA });
      dismissable({ layer: () => b, anchor: anchorB, close: closeB });
      return document.createComment('');
    }, host);
    const esc = (el: Element) =>
      el.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }));
    // from a panel: the topmost (B) takes it, A does not
    panel.focus();
    expect(esc(panel)).toBe(false);
    expect(closeB).toHaveBeenCalledWith('escape');
    expect(closeA).not.toHaveBeenCalled();
    // from inside B (its caller places no focus): the focus goes back to B's anchor
    inB.focus();
    esc(inB);
    expect(document.activeElement).toBe(anchorB);
  });

  it('not from a text field or another surface (a window, a dialog it was not opened from); yes from its own dialog', () => {
    const host = document.createElement('div');
    const field = document.createElement('input');
    const other = document.createElement('div');
    other.setAttribute('role', 'dialog');
    const inOther = document.createElement('button');
    other.append(inOther);
    // a popover (a dialog) with the layer's anchor in it: a select opened from it
    const own = document.createElement('div');
    own.setAttribute('role', 'dialog');
    const anchor = document.createElement('button');
    const inOwn = document.createElement('button');
    own.append(anchor, inOwn);
    document.body.append(field, other, own, host);
    const close = vi.fn();
    const el = document.createElement('div');
    host.append(el);
    render(() => {
      dismissable({ layer: () => el, anchor, close });
      return document.createComment('');
    }, host);
    const esc = (t: Element) =>
      t.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }));
    esc(field);
    esc(inOther);
    expect(close).not.toHaveBeenCalled();
    esc(inOwn);
    expect(close).toHaveBeenCalledWith('escape');
  });
});
