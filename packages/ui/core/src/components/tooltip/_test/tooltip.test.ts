// @vitest-environment jsdom
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { createRoot, runInScope, ViewScope } from '../../../dom/index.js';
import { hover } from '../../../testing/gestures.js';
import { installTooltips } from '../tooltip.js';

// A tip whose anchor goes (a panel closed under a resting pointer) must not stay on screen.

describe('tooltips', () => {
  let root: HTMLElement;
  let uninstall: () => void;
  beforeEach(() => {
    vi.useFakeTimers();
    root = document.createElement('div');
    document.body.append(root);
    root.innerHTML = '<div id="panel"><button id="a" data-tip="Reset">x</button></div>';
    // In a scope, as the shell installs them (its listeners are scoped).
    uninstall = createRoot((dispose) => {
      const off = installTooltips(root);
      return () => {
        off();
        dispose();
      };
    });
  });
  afterEach(() => {
    uninstall();
    root.remove();
    vi.useRealTimers();
  });
  const tip = () => root.querySelector<HTMLElement>('[role="tooltip"]') as HTMLElement;
  const over = (el: Element) => hover(el);
  const a = () => root.querySelector('#a') as HTMLElement;

  it('shows after the delay and hides on pointerout', () => {
    over(a());
    expect(tip().hidden).toBe(true);
    vi.advanceTimersByTime(400);
    expect(tip().hidden).toBe(false);
    expect(tip().textContent).toBe('Reset');
    a().dispatchEvent(new PointerEvent('pointerout', { bubbles: true }));
    expect(tip().hidden).toBe(true);
  });

  it('a key in it is a piece of its own, left to right (keys §1): the words as given', () => {
    const keysOf = (text: string) => {
      a().setAttribute('data-tip', text);
      over(a());
      vi.advanceTimersByTime(400);
      expect(tip().textContent).toBe(text);
      const keys = [...tip().children].map((k) => `${k.getAttribute('dir')} ${k.textContent}`);
      a().dispatchEvent(new PointerEvent('pointerout', { bubbles: true }));
      return keys;
    };
    expect(keysOf('Back (⌥←)')).toEqual(['ltr ⌥←']);
    expect(keysOf('Back (Alt+←) · Ctrl+Shift+Z')).toEqual(['ltr Alt+←', 'ltr Ctrl+Shift+Z']);
    expect(keysOf('Reset (Esc) <b>+1</b>')).toEqual([]);
  });

  it('is none over the open menu of its own button, and is back once that closed', () => {
    a().setAttribute('aria-haspopup', 'menu');
    a().setAttribute('aria-expanded', 'true');
    over(a());
    vi.advanceTimersByTime(400);
    expect(tip().hidden).toBe(true);
    a().removeAttribute('aria-expanded');
    a().dispatchEvent(new PointerEvent('pointerout', { bubbles: true }));
    over(a());
    vi.advanceTimersByTime(400);
    expect(tip().hidden).toBe(false);
  });

  it('is never shown empty (an empty data-tip: a tooltip without a name)', () => {
    a().dataset.tip = '';
    over(a());
    vi.advanceTimersByTime(400);
    expect(tip().hidden).toBe(true);
  });

  it('none for what comes under a resting pointer, until it moves; the one before it ends', () => {
    const at = { clientX: 30, clientY: 30 };
    hover(a(), at);
    vi.advanceTimersByTime(400);
    expect(tip().textContent).toBe('Reset');
    root.insertAdjacentHTML('beforeend', '<button id="n" data-tip="Next">y</button>');
    const next = root.querySelector('#n')!;
    next.dispatchEvent(new PointerEvent('pointerover', { bubbles: true, ...at }));
    vi.advanceTimersByTime(2000);
    expect(tip().hidden).toBe(true);
    next.dispatchEvent(new PointerEvent('pointermove', { bubbles: true, clientX: 31, clientY: 30 }));
    vi.advanceTimersByTime(400);
    expect(tip().textContent).toBe('Next');
  });

  it('none for a text field the program focused or a press did; Tab into it shows it, and a button’s focus always', () => {
    root.insertAdjacentHTML('beforeend', '<input id="f" data-tip="A name"><button id="p" data-tip="Pin">p</button>');
    const focus = (id: string) => {
      const el = root.querySelector<HTMLElement>(id)!;
      // jsdom has no :focus-visible; a browser's text field always matches it
      el.matches = (() => true) as unknown as typeof el.matches;
      el.focus();
    };
    const shown = () => !tip().hidden && tip().textContent;
    const press = (key: string) => root.dispatchEvent(new KeyboardEvent('keydown', { key, bubbles: true }));
    focus('#f');
    expect(shown()).toBe(false);
    focus('#p');
    expect(shown()).toBe('Pin');
    press('Enter');
    focus('#f');
    expect(shown()).toBe(false);
    focus('#p');
    press('Tab');
    focus('#f');
    expect(shown()).toBe('A name');
  });

  it('hides when its anchor is removed, at the next pointer event in the root', () => {
    over(a());
    vi.advanceTimersByTime(400);
    expect(tip().hidden).toBe(false);
    a().remove();
    root.dispatchEvent(new PointerEvent('pointermove', { bubbles: true }));
    expect(tip().hidden).toBe(true);
  });

  it('is not shown for an anchor removed while the pointer rested', () => {
    over(a());
    a().remove();
    vi.advanceTimersByTime(400);
    expect(tip().hidden).toBe(true);
  });

  it('is never shown for an anchor in an inert part (a hidden panel)', () => {
    document.getElementById('panel')!.setAttribute('inert', '');
    over(a());
    vi.advanceTimersByTime(400);
    expect(tip().hidden).toBe(true);
  });

  it('ends when the pointer moves over something that is not the anchor', () => {
    over(a());
    vi.advanceTimersByTime(400);
    expect(tip().hidden).toBe(false);
    root.dispatchEvent(new PointerEvent('pointermove', { bubbles: true }));
    expect(tip().hidden).toBe(true);
  });

  it("draws a cut-off tree row's card at the row's height, each part in its own size and weight", () => {
    root.insertAdjacentHTML(
      'beforeend',
      '<div id="row" data-tip-row=""><span data-tip-part="" style="font-size: 12px; font-weight: 500">Map of a model</span>' +
        '<span data-tip-part="" style="font-size: 11px">1098 beads</span></div>',
    );
    const row = root.querySelector('#row') as HTMLElement;
    const label = row.firstElementChild as HTMLElement;
    // jsdom has no layout: the label is cut off, the row 26 px high, the card's line 16.8 px.
    Object.defineProperty(label, 'scrollWidth', { value: 120 });
    Object.defineProperty(label, 'clientWidth', { value: 60 });
    row.getBoundingClientRect = () =>
      ({ top: 100, height: 26, left: 0, right: 200, bottom: 126, width: 200 }) as DOMRect;
    Object.defineProperty(row, 'offsetHeight', { value: 26 });
    tip().style.lineHeight = '16.8px';
    over(label);
    vi.advanceTimersByTime(400);
    expect(tip().hidden).toBe(false);
    const [a, b] = [...tip().querySelectorAll('span')];
    expect([a.textContent, a.style.fontSize, a.style.fontWeight]).toEqual(['Map of a model', '12px', '500']);
    expect([b.textContent, b.style.fontSize]).toEqual(['1098 beads', '11px']);
    expect(Number.parseFloat(tip().style.paddingBlock)).toBeCloseTo(4.6);
    // Wrapped, taller than the row: the card keeps its own padding.
    label.dispatchEvent(new PointerEvent('pointerout', { bubbles: true }));
    Object.defineProperty(tip(), 'offsetHeight', { value: 60 });
    over(label);
    vi.advanceTimersByTime(400);
    expect(tip().hidden).toBe(false);
    expect(tip().style.paddingBlock).toBe('');
  });

  it("puts a row's card outside its edge: on the side the edge asks for, else the roomier side", () => {
    const rect = (left: number, right: number, top = 100, height = 24) =>
      ({ left, right, top, bottom: top + height, width: right - left, height, x: left, y: top }) as DOMRect;
    root.insertAdjacentHTML(
      'beforeend',
      '<div id="edge" data-tip-edge=""><div id="r" data-tip-row=""><span data-tip-part="">A long name</span></div></div>',
    );
    const edge = root.querySelector('#edge') as HTMLElement;
    const row = root.querySelector('#r') as HTMLElement;
    const part = row.firstElementChild as HTMLElement;
    Object.defineProperty(part, 'scrollWidth', { value: 120 });
    Object.defineProperty(part, 'clientWidth', { value: 60 });
    const window1000 = vi.spyOn(window, 'innerWidth', 'get').mockReturnValue(1000);
    row.getBoundingClientRect = () => rect(700, 940);
    Object.defineProperty(tip(), 'offsetWidth', { value: 200 });
    const x = () => Number(/translate\((-?[\d.]+)px/.exec(tip().style.transform)?.[1]);
    const showAt = (left: number, right: number, ask = '') => {
      part.dispatchEvent(new PointerEvent('pointerout', { bubbles: true }));
      edge.dataset.tipEdge = ask;
      edge.getBoundingClientRect = () => rect(left, right, 0, 600);
      over(part);
      vi.advanceTimersByTime(400);
    };
    // A panel at the right: the room is on its left (toward the main area).
    showAt(680, 960);
    expect(tip().hidden).toBe(false);
    expect(x()).toBe(680 - 8 - 200);
    // A panel at the left: its right.
    showAt(0, 300);
    expect(x()).toBe(308);
    // Asked for the right, with room there: the right, though the left has more.
    showAt(500, 700, 'right');
    expect(x()).toBe(708);
    window1000.mockRestore();
  });

  it("shows a row's card when the keyboard focuses the row (a tree's arrows), not a button in it", () => {
    root.insertAdjacentHTML(
      'beforeend',
      '<div id="k" data-tip-row="" tabindex="0"><span data-tip-part="">A long name</span><button id="kb">x</button></div>',
    );
    const row = root.querySelector('#k') as HTMLElement;
    const part = row.firstElementChild as HTMLElement;
    Object.defineProperty(part, 'scrollWidth', { value: 120 });
    Object.defineProperty(part, 'clientWidth', { value: 60 });
    // jsdom has no :focus-visible; the row matches it here.
    const matches = row.matches.bind(row);
    row.matches = ((s: string) => (s === ':focus-visible' ? true : matches(s))) as typeof row.matches;
    row.focus();
    expect(tip().hidden).toBe(false);
    (root.querySelector('#kb') as HTMLElement).focus();
    expect(tip().hidden).toBe(true);
  });

  it('waits for its delay on the scope: none shows while the scope is paused, the wait resumes with it', () => {
    const scoped = document.createElement('div');
    document.body.append(scoped);
    scoped.innerHTML = '<button id="b" data-tip="Center">x</button>';
    const scope = new ViewScope();
    const off = runInScope(scope, () => installTooltips(scoped));
    const b = scoped.querySelector('#b')!;
    const tipB = () => scoped.querySelector<HTMLElement>('[role="tooltip"]')!;
    over(b);
    scope.setActive(false);
    vi.advanceTimersByTime(400);
    expect(tipB().hidden).toBe(true);
    scope.setActive(true);
    vi.advanceTimersByTime(400);
    expect(tipB().hidden).toBe(false);
    off();
    scope.dispose();
    scoped.remove();
  });

  it('its element goes with the scope it was made in, as with the uninstall: one end', () => {
    const at = document.body.appendChild(document.createElement('div'));
    const scope = new ViewScope();
    const off = runInScope(scope, () => installTooltips(at));
    expect(at.querySelector('[role="tooltip"]')).not.toBeNull();
    scope.dispose();
    expect(at.querySelector('[role="tooltip"]')).toBeNull();
    off();
    at.remove();
  });

  it('its anchor gone, it goes, with no pointer event after (popover §3)', async () => {
    vi.useRealTimers();
    const b = root.querySelector<HTMLElement>('#a')!;
    vi.spyOn(b, 'matches').mockReturnValue(true);
    b.dispatchEvent(new FocusEvent('focusin', { bubbles: true }));
    expect(tip().hidden).toBe(false);
    b.remove();
    await Promise.resolve();
    expect(tip().hidden).toBe(true);
  });

  describe('groups', () => {
    const out = (el: Element) => el.dispatchEvent(new PointerEvent('pointerout', { bubbles: true }));
    const move = (from: Element, to: Element) => {
      out(from);
      over(to);
    };
    beforeEach(() => {
      // In the panel: the root's own child is the tip.
      document.getElementById('panel')!.innerHTML =
        '<div role="toolbar" id="t"><button id="b1" data-tip="One">1</button><button id="b2" data-tip="Two">2</button></div>' +
        '<div role="toolbar" id="u"><button id="c1" data-tip="Other">1</button></div>' +
        '<div id="plain"><button id="p1" data-tip="P1">1</button><button id="p2" data-tip="P2">2</button></div>' +
        '<div data-tip-group="g"><i id="g1" data-tip="G1"></i><i id="g2" data-tip="G2"></i></div>' +
        '<div role="toolbar"><div data-tip-group="none"><button id="n1" data-tip="N1">1</button><button id="n2" data-tip="N2">2</button></div></div>';
    });
    const $ = (id: string) => root.querySelector('#' + id) as HTMLElement;

    it('a tip moves to the next item of its group at once', () => {
      over($('b1'));
      vi.advanceTimersByTime(400);
      expect(tip().textContent).toBe('One');
      move($('b1'), $('b2'));
      expect(tip().hidden).toBe(false);
      expect(tip().textContent).toBe('Two');
    });

    it('a tip in another group, or in none, waits', () => {
      over($('b1'));
      vi.advanceTimersByTime(400);
      move($('b1'), $('c1'));
      expect(tip().hidden).toBe(true);
      vi.advanceTimersByTime(400);
      expect(tip().textContent).toBe('Other');
      move($('c1'), $('p1'));
      vi.advanceTimersByTime(100);
      expect(tip().hidden).toBe(true);
      vi.advanceTimersByTime(400);
      expect(tip().textContent).toBe('P1');
      move($('p1'), $('p2'));
      expect(tip().hidden).toBe(true);
    });

    it('warm while the pointer stays in the group (a toolbar, an explicit group); left, the grace, then it waits', () => {
      for (const [first, gap, next] of [
        ['b1', 't', 'b2'],
        ['g1', 'g1', 'g2'],
      ]) {
        over($(first));
        vi.advanceTimersByTime(400);
        // out onto the group's own gap, resting there long past the grace
        $(first).dispatchEvent(new PointerEvent('pointerout', { bubbles: true, relatedTarget: $(gap).parentElement }));
        over(gap === first ? $(first).parentElement! : $(gap));
        vi.advanceTimersByTime(2000);
        over($(next));
        expect(tip().hidden, `${next}: at once in its group`).toBe(false);
        // out of the group: within the grace still at once, after it the group waits again
        out($(next));
        vi.advanceTimersByTime(250);
        over($(first));
        expect(tip().hidden).toBe(false);
        out($(first));
        vi.advanceTimersByTime(400);
        over($(next));
        expect(tip().hidden, `${next}: waits once left`).toBe(true);
        vi.advanceTimersByTime(400);
        out($(next));
      }
    });

    it('an explicit group hands off; data-tip-group="none" opts out of an implicit one', () => {
      over($('g1'));
      vi.advanceTimersByTime(400);
      move($('g1'), $('g2'));
      expect(tip().textContent).toBe('G2');
      move($('g2'), $('n1'));
      vi.advanceTimersByTime(400);
      expect(tip().textContent).toBe('N1');
      move($('n1'), $('n2'));
      expect(tip().hidden).toBe(true);
    });

    it("keeps the keyboard's own rule: focus shows at once, in any group", () => {
      const focus = (el: HTMLElement) => {
        el.matches = (() => true) as unknown as typeof el.matches;
        el.dispatchEvent(new FocusEvent('focusin', { bubbles: true }));
      };
      focus($('p1'));
      expect(tip().textContent).toBe('P1');
      focus($('c1'));
      expect(tip().textContent).toBe('Other');
    });
  });
});
