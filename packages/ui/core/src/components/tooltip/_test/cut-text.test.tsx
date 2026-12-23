/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Cut text (styles §10, shared patterns): a row's, a caption's, a toolbar's and a selection bar's words show their whole
// text on hover only while they are cut, through the tooltip layer's one rule. jsdom lays nothing out: each case gives
// the part both its boxes (the text's width and the room it has), and the generated CSS is read to hold that the part
// clips there (one line, overflow hidden), so the given box is one the styles can draw.

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { createRoot, dragBegan, flush, render } from '../../../dom/index.js';
import { cutWords } from '../../../styles/cut.js';
import { CutLine, CutText } from '../../cut-text/cut-text.js';
import { fieldEdit } from '../../field/field-edit.js';
import { reorderRows } from '../../reorder/drag-to-reorder.js';
import { ViewRow } from '../../view/row.js';
import { state } from '../../../state.js';
import { hover as moveOnto } from '../../../testing/gestures.js';
import { SelectionBar } from '../../../status/selection-bar.js';
import { Toolbar } from '../../toolbar/toolbar.js';
import { Tree } from '../../tree/tree.js';
import { installTooltips, titleWithCut } from '../tooltip.js';

const generated = (dir: string, file: string) =>
  readFileSync(path.resolve(import.meta.dirname, '../../..', dir, '_generated', file), 'utf8');
/** The declarations of a rule in a generated module (`selector {` up to its closing brace). */
const rule = (css: string, selector: string) => {
  const at = css.indexOf(`${selector} {`);
  return at < 0 ? '' : css.slice(at, css.indexOf('}', at));
};

/** A laid-out box: the text's own width and the room the part has (px). */
function box(el: Element, text: number, room: number) {
  Object.defineProperty(el, 'scrollWidth', { configurable: true, value: Math.max(text, room) });
  Object.defineProperty(el, 'clientWidth', { configurable: true, value: room });
}

let root: HTMLElement;
let uninstall: () => void;
let disposers: (() => void)[] = [];
beforeEach(() => {
  vi.useFakeTimers();
  root = document.createElement('div');
  document.body.append(root);
  uninstall = createRoot((dispose) => {
    const off = installTooltips(root);
    return () => {
      off();
      dispose();
    };
  });
});
afterEach(() => {
  for (const d of disposers) d();
  disposers = [];
  uninstall();
  root.remove();
  vi.useRealTimers();
});

const mount = (view: () => any) => {
  const host = document.createElement('div');
  root.append(host);
  disposers.push(render(view, host));
  flush();
  return host;
};
const tip = () => root.querySelector<HTMLElement>('[role="tooltip"]')!;
const hover = (el: Element) => {
  moveOnto(el);
  vi.advanceTimersByTime(400);
};
const leave = (el: Element) => el.dispatchEvent(new PointerEvent('pointerout', { bubbles: true }));
/** The tip's text, or undefined while none shows. */
const shown = () => (tip().hidden ? undefined : tip().textContent);

describe('a row (ViewRow)', () => {
  it('is a line of a name and what trails it (styles §10), its tip the row’s', () => {
    const host = mount(() => <ViewRow label="A name" description="what it holds" />);
    const line = host.querySelector('[data-cut-line]')!;
    expect(line.hasAttribute('data-tip-overflow')).toBe(false);
    const [label, description] = line.children;
    expect(label.hasAttribute('data-words') && !label.hasAttribute('data-trails')).toBe(true);
    expect(description.hasAttribute('data-words') && description.hasAttribute('data-trails')).toBe(true);
  });

  it('shows its parts whole beside it while one is cut, none while both fit', () => {
    const host = mount(() => <ViewRow label="A long name of a thing" description="what it holds" />);
    const row = host.querySelector<HTMLElement>('[data-tip-row]')!;
    const [label, description] = row.querySelectorAll<HTMLElement>('[data-tip-part]');
    box(label, 80, 80);
    box(description, 40, 60);
    hover(label);
    expect(shown()).toBeUndefined();
    leave(label);
    box(label, 140, 80);
    hover(label);
    expect(shown()).toContain('A long name of a thing');
    expect(shown()).toContain('what it holds');
  });
});

describe("a tree's row (TreeRowView)", () => {
  it('is a ViewRow: its label and description the row tip’s parts, whole while cut', () => {
    const rows = state([{ id: 'a' }]);
    const host = mount(() => (
      <Tree
        rows={rows}
        rowKey={(r) => r.id}
        level={() => 0}
        render={() => ({ label: 'A long name of a thing', description: 'what it holds' })}
      />
    ));
    const row = host.querySelector<HTMLElement>('[role="treeitem"]')!;
    expect(row.hasAttribute('data-tip-row')).toBe(true);
    const [label, description] = row.querySelectorAll<HTMLElement>('[data-tip-part]');
    expect([label.textContent, description.textContent]).toEqual(['A long name of a thing', 'what it holds']);
    box(label, 60, 80);
    box(description, 30, 40);
    hover(label);
    expect(shown()).toBeUndefined();
    leave(label);
    box(description, 90, 40);
    hover(description);
    expect(shown()).toContain('what it holds');
  });
});

describe('an element that takes `data-tip-overflow`', () => {
  it('shows its own text only while cut', () => {
    const host = mount(() => <span data-tip-overflow="">A caption’s long value</span>);
    const el = host.firstElementChild!;
    box(el, 50, 80);
    hover(el);
    expect(shown()).toBeUndefined();
    leave(el);
    box(el, 120, 80);
    hover(el);
    expect(shown()).toBe('A caption’s long value');
  });
});

describe('an element’s words over its parts', () => {
  it('a label and its words in two parts that touch read as two words; their own spaces kept, text runs on', () => {
    const host = mount(() => (
      <span data-tip-overflow="">
        <span>Loading the notes</span>
        <span>1.2 of 3.4 MB</span>
        <span> spaced</span>
        <span />
        <span>after</span>, H<sub>2</sub>O
      </span>
    ));
    const el = host.firstElementChild!;
    box(el, 300, 80);
    hover(el);
    expect(shown()).toBe('Loading the notes 1.2 of 3.4 MB spaced after, H2O');
  });
});

describe('a row’s card joins its parts', () => {
  it('the label and the description with " · "', () => {
    const host = mount(() => <ViewRow label="A long name of a thing" description="what it holds" />);
    const [label, description] = host.querySelectorAll<HTMLElement>('[data-tip-part]');
    box(label, 140, 80);
    box(description, 40, 60);
    hover(label);
    expect(shown()).toBe('A long name of a thing · what it holds');
  });
});

describe('never over a title the element has', () => {
  it('a cut element with a native title shows no tip of its own (the browser’s)', () => {
    const host = mount(() => (
      <span data-tip-overflow="" title="Its own title">
        A caption’s long value
      </span>
    ));
    const el = host.firstElementChild!;
    box(el, 120, 80);
    hover(el);
    expect(shown()).toBeUndefined();
  });

  it('a cut row with a title shows no card', () => {
    const host = mount(() => <ViewRow label="A long name of a thing" title="Its own title" />);
    const label = host.querySelector<HTMLElement>('[data-tip-part]')!;
    box(label, 140, 80);
    hover(label);
    expect(shown()).toBeUndefined();
  });

  it('a titled element keeps its title; its own cut words are said before it, only while cut', () => {
    const host = mount(() => (
      <button type="button" data-tip="Open the list of what is loaded">
        <span data-tip-part="">Three things loaded from a long address</span>
      </button>
    ));
    const button = host.firstElementChild!;
    const words = button.firstElementChild!;
    box(words, 60, 80);
    hover(words);
    expect(shown()).toBe('Open the list of what is loaded');
    leave(words);
    box(words, 200, 80);
    hover(words);
    expect(shown()).toBe('Three things loaded from a long address · Open the list of what is loaded');
    // whole: the tip wraps, never cut by its one line
    expect(tip().dataset.kind).toBe('overflow');
  });

  it('words its title already says are not said twice', () => {
    const host = mount(() => (
      <button type="button" data-tip="Frame 12 of 240">
        <span data-tip-part="">Frame 12 of 240</span>
      </button>
    ));
    const words = host.querySelector('span')!;
    box(words, 200, 80);
    hover(words);
    expect(shown()).toBe('Frame 12 of 240');
  });
});

describe("the toolbar's words (Toolbar's captions)", () => {
  const css = generated('components/toolbar', 'toolbar.module.css.ts');

  it('a caption is one line that clips past its width', () => {
    const caption = rule(css, '.msui-toolbar-caption');
    expect(caption).toContain('white-space: nowrap');
    expect(caption).toContain('overflow: hidden');
    expect(caption).toContain('max-width: calc(60 * var(--msui-unit))');
  });

  it('cut, the button’s tip says it whole before the title; whole, the title alone', () => {
    const host = mount(() => (
      <Toolbar
        groups={[
          {
            id: 'g',
            items: [
              { id: 'a', icon: 'check', label: 'Allow these, once', caption: 'Allow once: a.org, b.org', run() {} },
            ],
          },
        ]}
      />
    ));
    const button = host.querySelector<HTMLElement>('[data-toolbar-button]')!;
    const caption = button.querySelector<HTMLElement>('[data-tip-part]')!;
    expect(caption.textContent).toBe('Allow once: a.org, b.org');
    box(caption, 150, 240);
    hover(caption);
    expect(shown()).toBe('Allow these, once');
    leave(caption);
    box(caption, 300, 240);
    hover(caption);
    expect(shown()).toBe('Allow once: a.org, b.org · Allow these, once');
  });
});

describe("a selection bar's words", () => {
  const css = generated('status', 'selection-bar.module.css.ts');

  it('on one line, cut after a whole word (styles §10)', () => {
    // the bar is a summary (`.summary`'s rule holds its line)
    expect(rule(css, '.msui-status-selection-bar-summary')).toContain('white-space: nowrap');
    const label = '4 files in a long folder';
    const host = mount(() => <SelectionBar count={state(4)} label={state(label)} clear={() => {}} />);
    expect(host.querySelector<HTMLElement>('[data-part="focus"] [data-tip-part]')!.dataset.words).toBe(cutWords(label));
  });

  it('without a focus: their whole text only while cut', () => {
    const host = mount(() => (
      <SelectionBar count={state(4)} label={state('4 files in a long folder')} clear={() => {}} />
    ));
    const words = host.querySelector<HTMLElement>('[data-part="focus"]')!;
    const text = words.querySelector<HTMLElement>('[data-tip-part]')!;
    box(text, 100, 120);
    hover(text);
    expect(shown()).toBeUndefined();
    leave(text);
    box(text, 200, 120);
    hover(text);
    expect(shown()).toBe('4 files in a long folder');
  });

  it('with a focus: the tip says what a press does, the words before it only while cut', () => {
    const host = mount(() => (
      <SelectionBar count={state(4)} label={state('4 files in a long folder')} focus={() => {}} clear={() => {}} />
    ));
    const words = host.querySelector<HTMLElement>('[data-part="focus"]')!;
    const text = words.querySelector<HTMLElement>('[data-tip-part]')!;
    box(text, 100, 120);
    hover(text);
    expect(shown()).toBe('Focus the selection');
    leave(text);
    box(text, 200, 120);
    hover(text);
    expect(shown()).toBe('4 files in a long folder · Focus the selection');
  });
});

describe("a menu button's caption (Toolbar)", () => {
  it('a button with a menu shows no title tip, yet its cut caption shows whole, away from the menu; whole, nothing', () => {
    const host = mount(() => (
      <Toolbar
        groups={[
          {
            id: 'g',
            items: [
              {
                id: 'm',
                icon: 'check',
                label: 'Levels',
                caption: 'Picking at the level of whole groups of things',
                menu: [{ id: 'a', label: 'A', run() {} }],
              },
            ],
          },
        ]}
      />
    ));
    const button = host.querySelector<HTMLElement>('[data-toolbar-button]')!;
    const caption = button.querySelector<HTMLElement>('[data-tip-part]')!;
    expect(button.hasAttribute('data-tip')).toBe(false);
    // menus open below a horizontal bar: the caption's tip above
    expect(button.dataset.tipSide).toBe('top');
    box(caption, 150, 240);
    hover(caption);
    expect(shown()).toBeUndefined();
    leave(caption);
    box(caption, 300, 240);
    hover(caption);
    expect(shown()).toBe('Picking at the level of whole groups of things');
  });

  it('a key caption drawn as a hint (no text of its own), cut: its tip says the key', () => {
    const host = mount(() => (
      <Toolbar
        groups={[
          {
            id: 'g',
            items: [
              {
                id: 'm',
                icon: 'check',
                label: 'Levels',
                caption: 'Ctrl+Shift+L',
                menu: [{ id: 'a', label: 'A', run() {} }],
              },
            ],
          },
        ]}
      />
    ));
    const caption = host.querySelector<HTMLElement>('[data-toolbar-button] [data-tip-part]')!;
    expect(caption.textContent).toBe('');
    box(caption, 300, 40);
    hover(caption);
    // isolated, left to right in every page (keys §1)
    expect(shown()).toBe('\u2066Ctrl+Shift+L\u2069');
  });
});

describe('a row reads its own parts', () => {
  it('a titled control in the row keeps its words: the card says the row’s label, not the control’s caption', () => {
    const host = mount(() => (
      <ViewRow
        label="A long name of a thing"
        trailing={
          <button type="button" data-tip="Open">
            <span data-tip-part="">3 more</span>
          </button>
        }
      />
    ));
    const label = host.querySelector<HTMLElement>('[data-tip-row] > * [data-tip-part]')!;
    const caption = host.querySelector<HTMLElement>('button [data-tip-part]')!;
    expect(label.textContent).toBe('A long name of a thing');
    box(label, 140, 80);
    box(caption, 40, 40);
    hover(label);
    expect(shown()).toBe('A long name of a thing');
    leave(label);
    // the control's caption cut alone: the row's card does not show (its own parts fit), the control's tip does
    box(label, 60, 80);
    box(caption, 80, 40);
    hover(caption);
    expect(shown()).toBe('3 more · Open');
  });
});

describe('a cut caption and its title never say a word twice (titleWithCut)', () => {
  it('the title alone when it says every cut word in its own way', () => {
    expect(titleWithCut('Allow these hosts for this file, once: a.org, b.org', 'Allow once: a.org, b.org')).toBe(
      'Allow these hosts for this file, once: a.org, b.org',
    );
  });
  it('the cut words alone when the title adds nothing to them', () => {
    expect(titleWithCut('Frames', '12 of 240 frames')).toBe('12 of 240 frames');
  });
  it('else the cut words, then the title; nothing cut, the title', () => {
    expect(titleWithCut('Focus the selection', '4 files in a folder')).toBe(
      '4 files in a folder · Focus the selection',
    );
    expect(titleWithCut('Open', '')).toBe('Open');
  });
  it('on a button: the title in other words with every cut word is the tip alone', () => {
    const host = mount(() => (
      <button type="button" data-tip="Allow these hosts for this file, once: a.org, b.org">
        <span data-tip-part="">Allow once: a.org, b.org</span>
      </button>
    ));
    const words = host.querySelector('span')!;
    box(words, 300, 240);
    hover(words);
    expect(shown()).toBe('Allow these hosts for this file, once: a.org, b.org');
  });
});

describe('never over a native title inside the anchor', () => {
  it('a cut element whose child under the pointer has a title shows no tip of its own; elsewhere in it, it does', () => {
    const host = mount(() => (
      <span data-tip-overflow="">
        Options <span title="Two changed: size, color">2 changed</span>
      </span>
    ));
    const el = host.firstElementChild!;
    const titled = el.querySelector('[title]')!;
    box(el, 120, 80);
    hover(titled);
    expect(shown()).toBeUndefined();
    hover(el);
    expect(shown()).toBe('Options 2 changed');
    // onto the titled child while shown: it ends
    moveOnto(titled);
    expect(shown()).toBeUndefined();
  });
});

describe('the whole text by the keyboard and by touch', () => {
  const press = (el: Element, type: string, at: { x?: number } = {}) =>
    el.dispatchEvent(
      new PointerEvent(type, {
        bubbles: true,
        composed: true,
        isPrimary: true,
        pointerId: 7,
        pointerType: 'touch',
        clientX: at.x ?? 0,
        clientY: 0,
      }),
    );
  /** The focus the keyboard gives (jsdom says `:focus-visible` of none). */
  const tabTo = (el: HTMLElement) => {
    const matches = el.matches.bind(el);
    el.matches = ((s: string) => s === ':focus-visible' || matches(s)) as typeof el.matches;
    el.focus();
  };
  /** A button with a cut text in it. */
  const button = (onClick = () => {}, title?: string) => {
    const host = mount(() => (
      <button type="button" data-tip={title} onClick={onClick}>
        <CutText text="Chain A of the long one" />
      </button>
    ));
    box(host.querySelector('[data-words]')!, 200, 80);
    return host.querySelector('button')!;
  };

  it('a focused control says the text cut inside it, with its title once', () => {
    tabTo(button());
    expect(shown()).toBe('Chain A of the long one');
    (document.activeElement as HTMLElement).blur();
    expect(shown()).toBeUndefined();
    tabTo(button(() => {}, 'Focus it'));
    expect(shown()).toBe('Chain A of the long one · Focus it');
  });

  it('a focused container says nothing of what it holds', () => {
    const host = mount(() => (
      <div tabIndex={0}>
        <CutText text="Chain A of the long one" />
      </div>
    ));
    box(host.querySelector('[data-words]')!, 200, 80);
    tabTo(host.firstElementChild as HTMLElement);
    expect(shown()).toBeUndefined();
  });

  it('a held press shows it, which stays as the finger leaves and clicks nothing; the next press ends it', () => {
    const clicked = vi.fn();
    const b = button(clicked);
    const words = b.querySelector('[data-words]')!;
    press(words, 'pointerover');
    press(words, 'pointerdown');
    vi.advanceTimersByTime(500);
    expect(shown()).toBeUndefined();
    vi.advanceTimersByTime(150);
    expect(shown()).toBe('Chain A of the long one');
    press(words, 'pointerup');
    press(words, 'pointerout');
    words.dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true }));
    expect(shown()).toBe('Chain A of the long one');
    expect(clicked).not.toHaveBeenCalled();
    press(words, 'pointerdown');
    expect(shown()).toBeUndefined();
    press(words, 'pointerup');
    words.dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true }));
    expect(clicked).toHaveBeenCalledTimes(1);
  });

  it('a held press on text that is whole is a press; a drag is none; a menu it opened covers it', () => {
    const clicked = vi.fn();
    const b = button(clicked);
    const words = b.querySelector('[data-words]')!;
    press(words, 'pointerdown');
    press(words, 'pointermove', { x: 40 });
    vi.advanceTimersByTime(700);
    expect(shown()).toBeUndefined();
    press(words, 'pointerdown');
    const menu = document.createElement('div');
    menu.setAttribute('role', 'menu');
    root.append(menu);
    vi.advanceTimersByTime(700);
    expect(shown()).toBeUndefined();
    menu.remove();
    box(words, 60, 80);
    press(words, 'pointerdown');
    vi.advanceTimersByTime(700);
    expect(shown()).toBeUndefined();
    words.dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true }));
    expect(clicked).toHaveBeenCalledTimes(1);
  });

  it('one hold, one tip: the inner of two layers answers', () => {
    const b = button();
    const inner = b.parentElement!;
    disposers.push(
      createRoot((dispose) => {
        const off = installTooltips(inner);
        return () => {
          off();
          dispose();
        };
      }),
    );
    press(b.querySelector('[data-words]')!, 'pointerdown');
    vi.advanceTimersByTime(700);
    const open = [...root.querySelectorAll<HTMLElement>('[role="tooltip"]')].filter((t) => !t.hidden);
    expect(open.map((t) => t.parentElement)).toEqual([inner]);
  });

  it('a drag that lifts under the finger: no tip after it, and one shown goes; the next press asks again', () => {
    const words = button().querySelector('[data-words]')!;
    press(words, 'pointerdown');
    vi.advanceTimersByTime(350);
    let on = true;
    dragBegan(document, () => on);
    vi.advanceTimersByTime(700);
    expect(shown()).toBeUndefined();
    press(words, 'pointerup');
    // it ends with no word of a pointer
    on = false;
    press(words, 'pointerdown');
    vi.advanceTimersByTime(700);
    expect(shown()).toBe('Chain A of the long one');
    dragBegan(document, () => false);
    expect(shown()).toBeUndefined();
  });

  it('an edit held by a key or by typing is no drag: a tip comes during it and after', () => {
    disposers.push(
      createRoot((dispose) => {
        const edit = fieldEdit<number>({ value: () => 1, set: () => {} });
        tabTo(button());
        for (const by of ['key', 'text'] as const) {
          edit.begin(by);
          (document.activeElement as HTMLElement).blur();
          tabTo(button());
          expect(shown()).toBe('Chain A of the long one');
          edit.end('commit');
        }
        edit.begin('pointer', 1);
        expect(shown()).toBeUndefined();
        edit.end('cancel');
        (document.activeElement as HTMLElement).blur();
        tabTo(button());
        expect(shown()).toBe('Chain A of the long one');
        return dispose;
      }),
    );
  });

  it('the focus’s own scroll keeps its tip; the wheel’s ends it', () => {
    tabTo(button());
    window.dispatchEvent(new Event('scroll'));
    expect(shown()).toBe('Chain A of the long one');
    window.dispatchEvent(new Event('wheel'));
    window.dispatchEvent(new Event('scroll'));
    expect(shown()).toBeUndefined();
  });

  it('a row lifted by the reorder’s hold shows no tip', () => {
    const host = mount(() => (
      <div>
        <div data-id="a">
          <CutText text="Chain A of the long one" />
        </div>
        <div data-id="b">B</div>
      </div>
    ));
    const list = host.firstElementChild as HTMLElement;
    list.setPointerCapture = () => {};
    disposers.push(
      createRoot((dispose) => {
        reorderRows(list, '[data-id]', () => {});
        return dispose;
      }),
    );
    const words = list.querySelector('[data-words]')!;
    box(words, 200, 80);
    press(words, 'pointerdown');
    vi.advanceTimersByTime(700);
    expect(list.querySelector('[data-dragging]')).not.toBeNull();
    expect(shown()).toBeUndefined();
    press(words, 'pointerup');
  });

  it('a description dropped whole is said too: by the pointer on the name, the focus and a held press', () => {
    const host = mount(() => <ViewRow label="A name" description="what it holds" />);
    const [label, description] = host.querySelector('[data-cut-line]')!.children;
    const row = label.closest<HTMLElement>('[data-tip-row]')!;
    const at = (el: Element, top: number) => (el.getBoundingClientRect = () => new DOMRect(0, top, 80, 16) as DOMRect);
    at(label.parentElement!, 0);
    at(label, 0);
    at(description, 0);
    hover(label);
    expect(shown()).toBeUndefined();
    leave(label);
    at(description, 32);
    hover(label);
    expect(shown()).toBe('A name · what it holds');
    leave(label);
    press(label, 'pointerdown');
    vi.advanceTimersByTime(700);
    expect(shown()).toBe('A name · what it holds');
    press(label, 'pointerdown');
    row.tabIndex = 0;
    tabTo(row);
    expect(shown()).toBe('A name · what it holds');
  });

  it('a line says what it dropped (`CutLine`)', () => {
    const host = mount(() => (
      <CutLine>
        <CutText text="A name" part />
        <CutText text="what it holds" trails part />
      </CutLine>
    ));
    const line = host.querySelector<HTMLElement>('[data-cut-line]')!;
    line.getBoundingClientRect = () => new DOMRect(0, 0, 80, 16);
    line.children[1].getBoundingClientRect = () => new DOMRect(0, 32, 80, 16);
    hover(line.children[0]);
    expect(shown()).toBe('A name what it holds');
  });
});
