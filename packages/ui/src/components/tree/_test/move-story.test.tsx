/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeAll, describe, expect, it } from 'vitest';
import { flush } from '../../../dom/index.js';
import { pointer, stubPointerCapture } from '../../../testing/gestures.js';
import * as Stories from '../_stories/tree.stories.js';

// The story is the contract: Move and paint draws what its note says (tree §5, §6).

beforeAll(stubPointerCapture);
afterEach(() => {
  for (const m of document.querySelectorAll('[role=menu]'))
    m.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
  document.body.innerHTML = '';
});

describe('Tree stories: Move and paint', () => {
  it('an empty group, a row’s menu with Move to…, and eyes a drag paints in one call', async () => {
    const el = (Stories.MoveAndPaint as { render: () => HTMLElement }).render();
    document.body.append(el);
    await Promise.resolve();
    flush();
    const tree = el.querySelector<HTMLElement>('[role="tree"]')!;
    const row = (label: string) =>
      [...tree.querySelectorAll<HTMLElement>('[role="treeitem"]')].find((r) => r.textContent?.includes(label))!;
    expect(row('Empty group').querySelector('[data-tree-empty]')).not.toBeNull();
    row('Sketch').dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true }));
    flush();
    const menu = document.querySelector<HTMLElement>('[role=menu]')!;
    expect(menu.textContent).toContain('Move to…');
    menu.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    // the eyes of the first theme's tree: Drafts, Outline, Sketch shown, Notes hidden
    const eyes = [...tree.querySelectorAll<HTMLElement>('[data-eye]')].slice(0, 4);
    eyes.forEach((eye, i) => {
      eye.getBoundingClientRect = () =>
        ({ top: i * 24, bottom: i * 24 + 24, height: 24, left: 270, right: 294, width: 24 }) as DOMRect;
    });
    eyes[1].dispatchEvent(pointer('pointerdown', { x: 280, y: 36 }));
    document.dispatchEvent(pointer('pointermove', { x: 280, y: 84 }));
    document.dispatchEvent(pointer('pointerup', { x: 280, y: 84 }));
    flush();
    expect(eyes.map((e) => e.getAttribute('aria-pressed'))).toEqual(['true', 'false', 'false', 'false']);
    expect(el.textContent).toContain('Hidden: 3, in one call.');
  });
});
