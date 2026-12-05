/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { flush } from '../../../../../dom/index.js';
import { motionOf, placedViews, Placements, PlacementsMock } from '../placements.js';
import { button, key, menuRow, mount, press, unmountAll } from './support.js';

// The Placements mock's twin: each placement from the view's menu, a refusal greyed, one over at a time, Escape, the
// motion.

let reduced = false;
beforeEach(() => {
  reduced = false;
  vi.stubGlobal('matchMedia', () => ({ matches: reduced, addEventListener() {}, removeEventListener() {} }));
});
afterEach(unmountAll);

const view = (root: HTMLElement, id: string) => root.querySelector<HTMLElement>(`[data-placed="${id}"]`)!;
const box = (el: HTMLElement) => [el.style.left, el.style.top, el.style.width, el.style.height].join(' ');
const motion = (root: HTMLElement) => root.querySelector('[data-readout="motion"]')!.textContent;

function choose(root: HTMLElement, viewTitle: string, row: string) {
  press(button(root, `Place ${viewTitle}`));
  press(menuRow(row));
  flush();
}

describe('Placements mock', () => {
  // The free rectangle: the 760 × 380 box less the 180 px left column.
  it('beside on each side takes 40 % of the free rectangle; the press toggles it', () => {
    const root = mount(() => <PlacementsMock />);
    press(button(root, 'Chart'));
    flush();
    expect(view(root, 'chart').getAttribute('data-placement')).toBe('beside');
    expect(box(view(root, 'chart'))).toBe('528px 0px 232px 380px');
    expect(motion(root)).toBe('motion cut');
    choose(root, 'Chart', 'Beside, left');
    expect(box(view(root, 'chart'))).toBe('180px 0px 232px 380px');
    expect(motion(root)).toBe('motion slide');
    choose(root, 'Chart', 'Beside, bottom');
    expect(box(view(root, 'chart'))).toBe('180px 228px 580px 152px');
    choose(root, 'Chart', 'Beside, top');
    expect(box(view(root, 'chart'))).toBe('180px 0px 580px 152px');
    expect(root.querySelector('[data-readout="content"]')!.textContent).toBe('content 180,152 580×228');
    press(button(root, 'Chart'));
    flush();
    expect(view(root, 'chart').style.display).toBe('none');
  });

  it('replace pauses the content; over dims it; a second over ends the first; Escape removes over', () => {
    const root = mount(() => <PlacementsMock />);
    choose(root, 'Chart', 'Replace the content');
    expect(box(view(root, 'chart'))).toBe('180px 0px 580px 380px');
    expect(root.querySelector<HTMLElement>('[data-paused]')!.style.display).toBe('grid');
    choose(root, 'Chart', 'Over the content');
    expect(motion(root)).toBe('motion fade');
    expect(box(view(root, 'chart'))).toBe('188px 8px 564px 364px');
    expect(root.querySelector<SVGGElement>('[data-canvas] svg g')!.style.opacity).toBe('0.6');
    choose(root, 'Properties', 'Over the content');
    expect(view(root, 'chart').getAttribute('data-placement')).toBe('off');
    expect(view(root, 'properties').getAttribute('data-placement')).toBe('over');
    key(button(root, 'Chart'), 'Escape');
    flush();
    expect(view(root, 'properties').getAttribute('data-placement')).toBe('off');
    expect(root.querySelector<SVGGElement>('[data-canvas] svg g')!.style.opacity).toBe('1');
  });

  it('a refused placement greys its row with its reason and changes nothing', () => {
    const root = mount(() => <PlacementsMock />);
    press(button(root, 'Place Properties'));
    const row = menuRow('Beside, right');
    expect(row.getAttribute('aria-disabled')).toBe('true');
    expect(row.getAttribute('aria-description') ?? row.getAttribute('data-tip') ?? row.title).toContain(
      'Properties is too wide to sit beside the content',
    );
    press(row);
    flush();
    expect(view(root, 'properties').getAttribute('data-placement')).toBe('off');
    const p = new Placements(placedViews);
    expect(p.place('properties', 'beside', 'right')).toEqual({
      ok: false,
      reason: 'Properties is too wide to sit beside the content',
    });
  });

  it('the motion: cut to or from off, fade into or out of over, slide between beside and replace; reduced, a fade', () => {
    expect(motionOf('off', 'beside', false)).toBe('cut');
    expect(motionOf('over', 'off', false)).toBe('cut');
    expect(motionOf('beside', 'over', false)).toBe('fade');
    expect(motionOf('beside', 'replace', false)).toBe('slide');
    expect(motionOf('beside', 'replace', true)).toBe('fade');
    reduced = true;
    const root = mount(() => <PlacementsMock />);
    press(button(root, 'Chart'));
    choose(root, 'Chart', 'Replace the content');
    expect(motion(root)).toBe('motion fade');
  });
});
