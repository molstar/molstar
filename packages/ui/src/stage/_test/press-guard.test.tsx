/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { createRoot } from '../../dom/index.js';
import { pressGuard } from '../press-guard.js';

// A press kept from a canvas (stage §3.4): what the canvas hears while it is kept, and after.

let dispose: (() => void) | undefined;
afterEach(() => {
  dispose?.();
  document.body.innerHTML = '';
});

const pointer = (type: string, buttons: number) => {
  const e = new PointerEvent(type, { bubbles: true, cancelable: true, pointerId: 1, buttons });
  Object.defineProperty(e, 'pointerType', { value: 'mouse' });
  return e;
};

describe('pressGuard', () => {
  it('a mouse release lost outside the window: the first move with no button lets go, and the page hears moves again', () => {
    const target = document.createElement('div');
    document.body.append(target);
    const guard = createRoot((d) => {
      dispose = d;
      return pressGuard(target);
    });
    const heard: string[] = [];
    window.addEventListener('mousemove', () => heard.push('mousemove'));
    guard.keep(1);
    // held, outside the stage: the canvas's drag listeners on the window hear nothing
    document.body.dispatchEvent(pointer('pointermove', 1));
    window.dispatchEvent(new MouseEvent('mousemove'));
    expect([guard.kept, heard]).toEqual([1, []]);
    // back over the page with no button: its release was lost
    document.body.dispatchEvent(pointer('pointermove', 0));
    window.dispatchEvent(new MouseEvent('mousemove'));
    expect([guard.kept, heard]).toEqual([-1, ['mousemove']]);
  });

  it('nothing listens while nothing is kept: a click on the target goes through', () => {
    const target = document.createElement('div');
    document.body.append(target);
    let clicks = 0;
    target.addEventListener('click', () => clicks++);
    const guard = createRoot((d) => {
      dispose = d;
      return pressGuard(target);
    });
    target.click();
    guard.keep(1);
    target.click();
    guard.giveBack();
    target.click();
    expect(clicks).toBe(2);
  });
});
