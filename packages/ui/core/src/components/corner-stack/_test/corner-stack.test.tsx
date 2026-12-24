/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { flush, onCleanup, render } from '../../../dom/index.js';
import { SlotsDemo, stackParts } from '../../../stage/_stories/slots.js';
import { type CornerPart, CornerStack, type CornerStackProps } from '../corner-stack.js';

// A corner stack (corner-stack §1): the corner's own chrome, then at most `max` parts (a state), the rest behind "N more" and
// back with "Fewer"; a part's own `when` decides whether it counts; a part made when shown, disposed when it goes.

beforeEach(() => {
  vi.stubGlobal('matchMedia', () => ({ matches: false }));
});

let disposers: (() => void)[] = [];
afterEach(() => {
  for (const d of disposers) d();
  disposers = [];
  document.body.innerHTML = '';
});

const made: string[] = [];
const gone: string[] = [];
const part = (id: string, when?: State<boolean>): CornerPart => ({
  id,
  view: () => {
    made.push(id);
    onCleanup(() => gone.push(id));
    return <span>{id}</span>;
  },
  ...(when ? { when } : {}),
});
const five = () => ['a', 'b', 'c', 'd', 'e'].map((id) => part(id));

function mount(props: CornerStackProps) {
  const container = document.createElement('div');
  document.body.append(container);
  disposers.push(render(() => <CornerStack {...props} />, container));
  flush();
  const shown = () => [...container.querySelectorAll<HTMLElement>('[data-stack-part]')].map((p) => p.dataset.stackPart);
  const button = () => container.querySelector<HTMLElement>('button');
  return { container, shown, button };
}

describe('CornerStack', () => {
  it('two parts by default, the rest behind "N more"; all, then back with "Fewer"', () => {
    const { shown, button } = mount({ parts: five() });
    expect(shown()).toEqual(['a', 'b']);
    expect(button()!.textContent).toBe('3 more');
    expect(button()!.getAttribute('aria-expanded')).toBe('false');
    button()!.click();
    flush();
    expect(shown()).toEqual(['a', 'b', 'c', 'd', 'e']);
    expect(button()!.textContent).toBe('Fewer');
    expect(button()!.getAttribute('aria-expanded')).toBe('true');
    button()!.click();
    flush();
    expect(shown()).toEqual(['a', 'b']);
  });

  it('`max` is a state: the app gives 1 while compact', () => {
    const max = new State(2);
    const { shown, button } = mount({ parts: five(), max });
    max.set(1);
    flush();
    expect(shown()).toEqual(['a']);
    expect(button()!.textContent).toBe('4 more');
    max.set(5);
    flush();
    expect(shown()).toHaveLength(5);
    expect(button()).toBeNull();
  });

  it('a part counts only while its own `when` holds', () => {
    const when = new State(false);
    const parts = [part('a'), part('b', when), part('c'), part('d')];
    const { shown, button } = mount({ parts });
    expect(shown()).toEqual(['a', 'c']);
    expect(button()!.textContent).toBe('1 more');
    when.set(true);
    flush();
    expect(shown()).toEqual(['a', 'b']);
    expect(button()!.textContent).toBe('2 more');
  });

  it('the corner’s own chrome first, never counted; the labels are the app’s', () => {
    const { container, button } = mount({
      parts: five(),
      own: <span data-own="">own</span>,
      labels: { more: (n) => `+${n}`, fewer: 'Less' },
    });
    const stack = container.querySelector('[data-msui-corner-stack]')!;
    expect(stack.firstElementChild!.querySelector('[data-own]')).not.toBeNull();
    expect(button()!.textContent).toBe('+3');
    button()!.click();
    flush();
    expect(button()!.textContent).toBe('Less');
  });

  it('a bottom corner reads down: the parts, "N more", the corner’s own chrome on the edge; opened, the button stays there', () => {
    const { container, button } = mount({ parts: five(), corner: 'bottom-left', own: <span data-own="">own</span> });
    const order = () => [...container.querySelector('[data-msui-corner-stack]')!.children].map((e) => e.textContent);
    expect(order()).toEqual(['a', 'b', '3 more', 'own']);
    button()!.click();
    flush();
    expect(order()).toEqual(['a', 'b', 'c', 'd', 'e', 'Fewer', 'own']);
  });

  it('a part is made when it shows and disposed when it goes', () => {
    made.length = 0;
    gone.length = 0;
    const max = new State(2);
    mount({ parts: five(), max });
    expect(made).toEqual(['a', 'b']);
    max.set(1);
    flush();
    expect(gone).toEqual(['b']);
  });

  it('the Slots story’s corner: five parts, two shown and "3 more"; one shown while compact', () => {
    const container = document.createElement('div');
    document.body.append(container);
    disposers.push(render(() => <SlotsDemo width={720} />, container));
    flush();
    const parts = () => container.querySelectorAll('[data-stack-part]').length;
    expect(stackParts).toHaveLength(5);
    expect(parts()).toBe(2);
    const more = [...container.querySelectorAll('button')].find((b) => b.textContent === '3 more')!;
    more.click();
    flush();
    expect(parts()).toBe(5);
    disposers.pop()?.();
    disposers.push(render(() => <SlotsDemo width={400} />, container));
    flush();
    expect(parts()).toBe(1);
    expect([...container.querySelectorAll('button')].some((b) => b.textContent === '4 more')).toBe(true);
  });
});

describe('CornerStack’s button', () => {
  it('is one button while anything is left out: pressing it or a change of `max` keeps it (and the focus on it)', () => {
    const max = new State(2);
    const { button } = mount({ parts: five(), max });
    const b = button()!;
    b.focus();
    b.click();
    flush();
    expect(button()).toBe(b);
    expect(b.textContent).toBe('Fewer');
    expect(document.activeElement).toBe(b);
    b.click();
    max.set(1);
    flush();
    expect(button()).toBe(b);
    expect(b.textContent).toBe('4 more');
    expect(document.activeElement).toBe(b);
  });

  it('is not left open when nothing is left out: it comes back collapsed', () => {
    const max = new State(2);
    const { shown, button } = mount({ parts: five(), max });
    button()!.click();
    flush();
    max.set(5);
    flush();
    expect(button()).toBeNull();
    max.set(2);
    flush();
    expect(shown()).toEqual(['a', 'b']);
    expect(button()!.textContent).toBe('3 more');
  });
});

describe('CornerStack’s parts', () => {
  it('a part’s view survives a change of the list around it (one keyed list)', () => {
    made.length = 0;
    gone.length = 0;
    const parts = new State<readonly CornerPart[]>([part('a'), part('b')]);
    const { shown } = mount({ parts, max: 3 });
    const a = document.querySelector('[data-stack-part="a"]');
    parts.set([...parts.value, part('c')]);
    flush();
    expect(shown()).toEqual(['a', 'b', 'c']);
    expect(document.querySelector('[data-stack-part="a"]')).toBe(a);
    expect(made).toEqual(['a', 'b', 'c']);
    expect(gone).toEqual([]);
  });
});
