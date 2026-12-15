/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import path from 'node:path';
import { State } from '@molstar/core/reactive';
import { describe, expect, it, vi } from 'vitest';
import { flush } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { accessibleName, axeViolations } from '../../../testing/axe.js';
import { applyGeneratedSheet, jsdomSheetText } from '../../../testing/sheet.js';
import { type ToolbarFace } from '../toolbar.js';
import { groups, key, mount, toolbarFixtures } from './toolbar-kit.js';

toolbarFixtures();

const toolbarModule = path.resolve(import.meta.dirname, '../_generated/toolbar.module.css.ts');

describe('Toolbar: the toolbar pattern', () => {
  it('is one Tab stop; the arrows along it move between buttons across blocks, wrapping; Home and End jump', () => {
    const t = mount({ groups: groups(), 'aria-label': 'Tools' });
    const bar = t.container.querySelector('[role="toolbar"]')!;
    expect(bar.getAttribute('aria-orientation')).toBe('horizontal');
    expect(t.container.querySelectorAll('[role="group"]')).toHaveLength(2);
    const [rotate, select, focus, expand] = t.buttons();
    expect(t.buttons().map((b) => b.tabIndex)).toEqual([0, -1, -1, -1]);
    rotate.focus();
    key(rotate, 'ArrowRight');
    expect(document.activeElement).toBe(select);
    key(select, 'ArrowRight');
    expect(document.activeElement).toBe(focus);
    expect(t.buttons().map((b) => b.tabIndex)).toEqual([-1, -1, 0, -1]);
    key(focus, 'End');
    expect(document.activeElement).toBe(expand);
    key(expand, 'ArrowRight');
    expect(document.activeElement).toBe(rotate);
    key(rotate, 'ArrowLeft');
    expect(document.activeElement).toBe(expand);
    key(expand, 'Home');
    expect(document.activeElement).toBe(rotate);
    // ↓ is not the bar's axis: it moves nothing here (rotate has no menu).
    key(rotate, 'ArrowDown');
    expect(document.activeElement).toBe(rotate);
  });

  it('groups by blocks by default; by separators on one surface, the arrows the same across groups', () => {
    const blocks = mount({ groups: groups() });
    expect(blocks.container.querySelector('[role="toolbar"]')!.getAttribute('data-grouping')).toBe('blocks');
    const t = mount({ groups: groups(), grouping: 'separators' });
    expect(t.container.querySelector('[role="toolbar"]')!.getAttribute('data-grouping')).toBe('separators');
    expect(t.container.querySelectorAll('[role="group"]')).toHaveLength(2);
    const [, select, focus] = t.buttons();
    select.focus();
    key(select, 'ArrowRight');
    expect(document.activeElement).toBe(focus);
  });

  it('right to left (`dir="rtl"`): ← moves on, → back', () => {
    const t = mount({ groups: groups() });
    t.container.setAttribute('dir', 'rtl');
    const [rotate, select, , expand] = t.buttons();
    rotate.focus();
    key(rotate, 'ArrowLeft');
    expect(document.activeElement).toBe(select);
    key(select, 'ArrowRight');
    expect(document.activeElement).toBe(rotate);
    key(rotate, 'ArrowRight');
    expect(document.activeElement).toBe(expand);
  });

  it('a vertical bar moves by ↓ and ↑, and skips a hidden button', async () => {
    const shown = state(true);
    const t = mount({ groups: groups({ select: { visible: shown } }), orientation: 'vertical' });
    const [rotate, select, focus] = t.buttons();
    rotate.focus();
    key(rotate, 'ArrowDown');
    expect(document.activeElement).toBe(select);
    shown.set(false);
    flush();
    expect(select.hidden).toBe(true);
    rotate.focus();
    key(rotate, 'ArrowDown');
    expect(document.activeElement).toBe(focus);
  });
});

describe('Toolbar: a caption that changes', () => {
  it('a state caption is followed in place: the same button, its focus kept', () => {
    const count = state('8 beads');
    const t = mount({
      groups: [{ id: 'g', items: [{ id: 's', icon: 'box', title: 'The selection', caption: count }] }],
    });
    const b = t.button('The selection');
    b.focus();
    expect(b.textContent).toContain('8 beads');
    expect(accessibleName(b)).toBe('8 beads, The selection');
    count.set('1 grain');
    flush();
    expect(t.button('The selection')).toBe(b);
    expect(b.textContent).toContain('1 grain');
    // its name follows: the words shown, then what a press does (styles §10, a name holds the visible words)
    expect(accessibleName(b)).toBe('1 grain, The selection');
    expect(document.activeElement).toBe(b);
  });
});

describe('Toolbar: a caption kept whole (styles §10)', () => {
  it('an item’s caption can say it is never cut: it wraps in the room its bar is given, no fade, no tip; every other cut', () => {
    const long = 'A caption far longer than the bar’s 240 pixels allow before it cuts the rest of these words off';
    const remove = applyGeneratedSheet(toolbarModule);
    try {
      const t = mount({
        captions: 'beside',
        groups: [
          {
            id: 'g',
            items: [
              { id: 'whole', icon: 'shield', title: 'Agree', caption: long, captionWhole: true, run: vi.fn() },
              { id: 'cut', icon: 'box', title: 'Other', caption: long, run: vi.fn() },
              {
                id: 'menu',
                icon: 'box',
                title: 'Menu',
                caption: long,
                captionWhole: true,
                menu: [{ id: 'one', label: 'One' }],
              },
            ],
          },
        ],
      });
      flush();
      const [whole, cut, menu] = t.buttons();
      const caption = (b: HTMLElement) => getComputedStyle(b.querySelector<HTMLElement>('.msui-toolbar-caption')!);
      expect(whole.hasAttribute('data-caption-whole')).toBe(true);
      expect(cut.hasAttribute('data-caption-whole')).toBe(false);
      // the whole one: no bound and no fade; the other bounded at 60 units (240px) and faded
      expect(caption(whole).maxWidth).toBe('none');
      expect(caption(whole).getPropertyValue('mask-image')).toBe('none');
      expect(caption(cut).maxWidth).toBe('calc(60 * var(--msui-unit))');
      expect(caption(cut).getPropertyValue('mask-image')).toMatch(/^linear-gradient/);
      // never past the room the bar is given: the button shrinks with it, the caption wraps onto the lines it needs
      const button = getComputedStyle(whole);
      expect(button.flexShrink).toBe('1');
      expect(button.whiteSpace).toBe('normal');
      expect(button.height).toBe('auto');
      expect(caption(whole).whiteSpace).toBe('normal');
      expect(caption(whole).getPropertyValue('overflow-wrap')).toBe('anywhere');
      // the other stays one line, its button a header high and not shrinking
      expect(getComputedStyle(cut).flexShrink).toBe('0');
      expect(caption(cut).whiteSpace).toBe('nowrap');
      // what holds it shrinks too, down to its content's least (`:has`, read from the generated rules)
      const css = jsdomSheetText(toolbarModule);
      const holds = css.slice(css.indexOf('.msui-toolbar-toolbar:has(.msui-toolbar-button[data-caption-whole])'));
      expect(holds).toMatch(/^[^{]*\.msui-toolbar-group:has\( ?> \.msui-toolbar-button\[data-caption-whole\]\) \{/);
      const body = holds.slice(holds.indexOf('{'), holds.indexOf('}'));
      expect(body).toContain('min-width: 0');
      expect(body).toContain('flex-shrink: 1');
      // never cut, so no tip says it whole: on a menu button (no title tip) none either
      expect(menu.hasAttribute('data-tip-overflow')).toBe(false);
      expect(whole.getAttribute('data-tip')).toBe('Agree');
      // its name reads the caption whole, as shown, then the title; a cut caption is named whole too
      expect(accessibleName(whole)).toBe(`${long}, Agree`);
      expect(accessibleName(cut)).toBe(`${long}, Other`);
    } finally {
      remove();
    }
  });
});

describe('Toolbar: a caption and a badge as one item', () => {
  for (const captions of ['beside', 'below'] as const) {
    it(`${captions}: one button, one Tab stop, named by its caption and title; the badge on the icon's corner, clear of the caption`, () => {
      const t = mount({
        captions,
        groups: [
          {
            id: 'g',
            items: [
              { id: 'pick', icon: 'mouse-pointer-2', title: 'Pick', caption: '12 picked', badge: 'box', run: vi.fn() },
              { id: 'next', icon: 'rotate-3d', title: 'Next', run: vi.fn() },
            ],
          },
        ],
      });
      flush();
      const [pick, next] = t.buttons();
      // one item: the caption and the badge are parts of the button, hidden from a reader; its name holds the caption's
      // words, then the title (WCAG 2.5.3, label in name)
      expect(t.buttons()).toHaveLength(2);
      expect(accessibleName(pick)).toBe('12 picked, Pick');
      expect(accessibleName(next)).toBe('Next');
      const caption = pick.querySelector<HTMLElement>('.msui-toolbar-caption')!;
      const badge = pick.querySelector<HTMLElement>('[data-toolbar-badge]')!;
      expect(caption.textContent).toBe('12 picked');
      expect(caption.getAttribute('aria-hidden')).toBe('true');
      expect(badge.getAttribute('aria-hidden')).toBe('true');
      expect(badge.querySelector('svg')).not.toBeNull();
      // nothing in it takes the focus of its own
      expect(pick.querySelectorAll('button, [tabindex]')).toHaveLength(0);
      // one Tab stop: the toolbar's roving one, the arrows to the next item, not into a part
      expect(t.buttons().filter((b) => b.tabIndex === 0)).toEqual([pick]);
      pick.focus();
      key(pick, 'ArrowRight');
      expect(document.activeElement).toBe(next);
      // the badge sits on the icon's corner (in the icon's box), the caption after the icon, outside it
      const face = badge.parentElement!;
      expect(face.className).toBe('msui-toolbar-face');
      expect(face.contains(caption)).toBe(false);
      expect(face.querySelector('.msui-toolbar-glyph svg')).not.toBeNull();
      t.dispose();
    });
  }

  it('a title that says its caption as shown is its name alone: no word said twice', () => {
    const t = mount({
      groups: [
        {
          id: 'g',
          items: [
            { id: 'c', icon: 'x', title: 'Cancel: nothing opens', caption: 'Cancel', run: vi.fn() },
            { id: 'f', icon: 'box', title: 'Frame 3 of 10', caption: 'frame 3 of 10', run: vi.fn() },
          ],
        },
      ],
    });
    flush();
    expect(t.buttons().map(accessibleName)).toEqual(['Cancel: nothing opens', 'Frame 3 of 10']);
    t.dispose();
  });

  it('a caption that is a key is its shortcut, drawn as a hint, out of its name: "Theme", not "⌘T, Theme"', async () => {
    const t = mount({
      groups: [
        {
          id: 'g',
          items: [
            { id: 't', icon: 'sun', title: 'Theme', caption: '⌘T', run: vi.fn() },
            { id: 'u', icon: 'box', title: 'Undo', caption: 'Ctrl+Shift+Z', run: vi.fn() },
            { id: 'w', icon: 'box', title: 'Pick', caption: '12 picked', run: vi.fn() },
          ],
        },
      ],
    });
    flush();
    const [theme, undo, pick] = t.buttons();
    // the key a hint, no text of the button's: the visible words are the name's
    expect(theme.textContent).toBe('');
    expect(theme.querySelector('[data-key-hint]')!.getAttribute('data-key-hint')).toBe('⌘T');
    expect(pick.textContent).toBe('12 picked');
    expect(pick.querySelector('[data-key-hint]')).toBeNull();
    expect(await axeViolations(theme.parentElement!)).toBe('');
    expect(accessibleName(theme)).toBe('Theme');
    expect(theme.getAttribute('aria-keyshortcuts')).toBe('Meta+T');
    expect(accessibleName(undo)).toBe('Undo');
    expect(undo.getAttribute('aria-keyshortcuts')).toBe('Control+Shift+Z');
    expect(pick.hasAttribute('aria-keyshortcuts')).toBe(false);
    t.dispose();
  });

  it('is a square button while its caption is empty, a captioned one as it has words', () => {
    const caption = state('');
    const t = mount({
      groups: [{ id: 'g', items: [{ id: 'a', icon: 'rotate-3d', title: 'Rotate', badge: 'box', caption }] }],
    });
    const a = t.button('Rotate');
    const words = a.querySelector<HTMLElement>('[data-tip-part]')!;
    expect(a.hasAttribute('data-captioned')).toBe(false);
    expect(words.hidden).toBe(true);
    expect(a.getAttribute('aria-label')).toBe('Rotate');
    caption.set('Box');
    flush();
    expect(a.hasAttribute('data-captioned')).toBe(true);
    expect(words.hidden).toBe(false);
    caption.set('');
    flush();
    expect(a.hasAttribute('data-captioned')).toBe(false);
    t.dispose();
  });

  it('its face changing keeps the badge (the icon is replaced, not the badge)', () => {
    const face = new State<ToolbarFace>({ icon: 'rotate-3d', title: 'Rotate' });
    const t = mount({
      groups: [{ id: 'g', items: [{ id: 'a', icon: 'rotate-3d', title: 'Rotate', face, badge: 'box', caption: 'x' }] }],
    });
    flush();
    face.set({ icon: 'mouse-pointer-2', title: 'Pick' });
    flush();
    const [a] = t.buttons();
    expect(a.getAttribute('aria-label')).toBe('x, Pick');
    expect(a.querySelector('[data-toolbar-badge] svg')).not.toBeNull();
    expect(a.querySelectorAll('.msui-toolbar-glyph svg')).toHaveLength(1);
    t.dispose();
  });
});
