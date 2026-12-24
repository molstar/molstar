// @vitest-environment jsdom
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import path from 'node:path';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { createRoot } from '../../../dom/index.js';
import { applyGeneratedSheet } from '../../../testing/sheet.js';
import { installTooltips } from '../tooltip.js';
import { hover } from '../../../testing/gestures.js';

// A layer inside another answers what happens in it (one tip, the nearest's); a tip is whole: it wraps, never cut.

describe('tooltip layers', () => {
  let outer: HTMLElement;
  let inner: HTMLElement;
  let uninstall: () => void;
  beforeEach(() => {
    vi.useFakeTimers();
    outer = document.createElement('div');
    outer.innerHTML =
      '<div id="inner"><button id="a" data-tip="Inside">x</button></div><button id="b" data-tip="Outside">y</button>';
    document.body.append(outer);
    inner = outer.querySelector<HTMLElement>('#inner')!;
    uninstall = createRoot((dispose) => {
      const offOuter = installTooltips(outer);
      const offInner = installTooltips(inner);
      return () => {
        offInner();
        offOuter();
        dispose();
      };
    });
  });
  afterEach(() => {
    uninstall();
    outer.remove();
    vi.useRealTimers();
  });
  const over = (id: string) => hover(outer.querySelector(`#${id}`)!);
  const shown = () => [...outer.querySelectorAll<HTMLElement>('[role="tooltip"]')].filter((t) => !t.hidden);

  it('one tip for an anchor inside both layers: the inner one’s', () => {
    over('a');
    vi.advanceTimersByTime(400);
    expect(shown().map((t) => t.textContent)).toEqual(['Inside']);
    expect(shown()[0].parentElement).toBe(inner);
  });

  it('the outer layer answers outside the inner one', () => {
    over('b');
    vi.advanceTimersByTime(400);
    expect(shown().map((t) => t.textContent)).toEqual(['Outside']);
    expect(shown()[0].parentElement).toBe(outer);
  });
});

describe('a tip is whole', () => {
  it('a title wraps at the tip’s width, never cut by an ellipsis', () => {
    const remove = applyGeneratedSheet(path.resolve(import.meta.dirname, '../_generated/tooltip.module.css.ts'));
    const tip = document.createElement('div');
    try {
      tip.className = 'msui-tooltip-tooltip';
      document.body.append(tip);
      const style = getComputedStyle(tip);
      expect(style.whiteSpace).toBe('normal');
      expect(style.textOverflow).not.toBe('ellipsis');
      expect(style.overflowWrap).toBe('anywhere');
      expect(style.maxWidth).toBe('min(240px, var(--msui-float-width, 240px))');
    } finally {
      tip.remove();
      remove();
    }
  });
});
