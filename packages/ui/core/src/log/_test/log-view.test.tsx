/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { DomHost, flush, render } from '../../dom/index.js';
import { showPopovers } from '../../testing/popovers.js';
import { shownInOrder } from '../../testing/virtual-list.js';
import { axeViolations } from '../../testing/axe.js';
import { type LogFilter, LogModel } from '../log-model.js';
import { DefaultLogViewLabels, LogView } from '../log-view.js';

// The log's view (log §3): recycled one-line rows, newest last and kept at the bottom, the filters and the text filter.

const host = DomHost.requestAnimationFrame;
let queue: ((t: number) => void)[] = [];
/** Runs the frames asked for. */
const tick = () => {
  for (let i = 0; i < 5 && queue.length; i++) {
    const q = queue;
    queue = [];
    for (const f of q) f(DomHost.now());
  }
  flush();
};

let removePopoverStyle: (() => void) | undefined;
beforeAll(() => {
  removePopoverStyle = showPopovers();
});
afterAll(() => removePopoverStyle?.());

beforeEach(() => {
  DomHost.requestAnimationFrame = (f) => void queue.push(f);
});
afterEach(() => {
  document.body.innerHTML = '';
  tick();
  DomHost.requestAnimationFrame = host;
  queue = [];
});

function mount(log: LogModel, kept?: LogFilter[]) {
  const el = document.createElement('div');
  document.body.append(el);
  const dispose = render(() => <LogView log={log} onFilter={kept ? (f) => kept.push(f) : undefined} />, el);
  return { el, dispose };
}

const texts = (el: HTMLElement) => {
  flush();
  return shownInOrder(el, '[data-kind]').map((e) => e.querySelector('[data-tip-part]')?.textContent ?? '');
};

const button = (root: ParentNode, label: string) =>
  // a kind's name ends in its count ("Errors 2")
  [...root.querySelectorAll('button')].find(
    (b) => b.getAttribute('aria-label')?.replace(/ \d+$/, '') === label,
  ) as HTMLButtonElement;
const pick = (el: HTMLElement, label: string) => button(el, label).click();
/** The More filters menu (the shared menu, opened if closed), in the document: it floats over the view. */
const more = (el: HTMLElement) => {
  if (!document.querySelector('[role=menu]')) {
    // pressed as a person does: the focus on the button first (the menu gives it back on closing)
    button(el, 'More filters').focus();
    pick(el, 'More filters');
    flush();
  }
  return document.querySelector<HTMLElement>('[role=menu]')!;
};
/** A menu row by its label (its count, a key hint's place, after it). */
const row = (menu: ParentNode, label: string) =>
  [...menu.querySelectorAll<HTMLElement>('[role^=menuitem]')].find(
    (r) => r.querySelector('[class*="label"]')?.textContent === label,
  );
/** A row of More filters run: the menu closes (the shared menu's rule). */
const pickMore = (el: HTMLElement, label: string) => {
  row(more(el), label)!.click();
  flush();
};

describe('LogView', () => {
  it('lists the entries oldest first, newest last, each a one-line row with the side tooltip', () => {
    const log = new LogModel();
    const { el } = mount(log);
    log.write({ text: 'first' });
    log.write({ text: 'second', kind: 'error', source: 'Plugin', detail: '3 ms' });
    log.flush();
    expect(texts(el)).toEqual(['first', 'second']);
    const row = shownInOrder(el, '[data-kind]')[1];
    expect(row.getAttribute('data-kind')).toBe('error');
    expect(row.hasAttribute('data-tip-row')).toBe(true);
    expect(row.textContent).toContain('3 ms · Plugin');
    const list = el.querySelector('[role=log]')!;
    expect(list.getAttribute('aria-live')).toBe('off');
  });

  it('renders a window of many entries in recycled rows, kept at the bottom as entries come', async () => {
    const log = new LogModel();
    const { el } = mount(log);
    for (let i = 0; i < 300; i++) log.write({ text: `Created ${i}`, source: 'Transforms' });
    await Promise.resolve();
    tick();
    const rows = [...el.querySelectorAll('[data-kind]')];
    expect(rows.length).toBeGreaterThan(20);
    expect(rows.length).toBeLessThan(120);
    expect(texts(el).at(-1)).toBe('Created 299');
    expect(texts(el)).not.toContain('Created 0');
    for (let i = 0; i < 10; i++) log.write({ text: `Updated ${i}`, source: 'Transforms' });
    await Promise.resolve();
    tick();
    expect(texts(el).at(-1)).toBe('Updated 9');
    // The same rows, re-pointed.
    expect([...el.querySelectorAll('[data-kind]')].every((r) => rows.includes(r))).toBe(true);
  });

  it('stays where it is while scrolled up, and follows again back at the end', async () => {
    const log = new LogModel();
    const { el } = mount(log);
    for (let i = 0; i < 300; i++) log.write({ text: `Created ${i}` });
    await Promise.resolve();
    tick();
    const viewport = el.querySelector('[role=log]')!.parentElement as HTMLElement;
    const at = (top: number) => {
      Object.defineProperty(viewport, 'scrollTop', { value: top, configurable: true, writable: true });
      Object.defineProperty(viewport, 'clientHeight', { value: 240, configurable: true });
      Object.defineProperty(viewport, 'scrollHeight', { value: 300 * 24, configurable: true });
      viewport.dispatchEvent(new Event('scroll'));
      tick();
    };
    at(0);
    log.write({ text: 'Newest' });
    await Promise.resolve();
    tick();
    // The bound (300) dropped the oldest; the window stayed at the top.
    expect(texts(el)[0]).toBe('Created 1');
    expect(texts(el)).not.toContain('Newest');
    at(300 * 24 - 240);
    log.write({ text: 'Newer still' });
    await Promise.resolve();
    tick();
    expect(texts(el).at(-1)).toBe('Newer still');
  });

  it('filters by kind (toggles), by source (the messages, a source) and by text; Escape empties the text', () => {
    const log = new LogModel();
    const { el } = mount(log);
    log.write({ text: 'Colored the body', detail: '12 ms' });
    log.write({ text: 'No such strand', kind: 'warning' });
    log.write({ text: 'Created Model', source: 'Transforms', detail: '3 ms' });
    log.write({ text: 'Created Sample', source: 'Transforms' });
    log.flush();
    flush();
    expect(texts(el)).toHaveLength(4);
    const pressed = () =>
      [...document.querySelectorAll('[aria-pressed=true]')].map((b) => b.getAttribute('aria-label'));
    expect(pressed()).toEqual(['All']);
    pickMore(el, 'Transforms');
    expect(log.filter.value).toEqual({ source: 'Transforms' });
    expect(texts(el)).toEqual(['Created Model', 'Created Sample']);
    pickMore(el, 'Messages');
    expect(texts(el)).toEqual(['Colored the body', 'No such strand']);
    pick(el, 'Warnings');
    expect(texts(el)).toEqual(['No such strand']);
    // the menu's choice in force: its button reads pressed (the menu closed when its row ran)
    expect(document.querySelector('[role=menu]')).toBeNull();
    expect(pressed()).toEqual(['Warnings 1', 'More filters']);
    pick(el, 'Info');
    expect(texts(el)).toEqual(['Colored the body', 'No such strand']);
    // A pressed source again: every source.
    pickMore(el, 'Messages');
    flush();
    expect(pressed()).toEqual(['Warnings 1', 'Info 3']);
    expect(texts(el)).toHaveLength(4);

    pick(el, 'All');
    const input = el.querySelector('input') as HTMLInputElement;
    input.value = 'model';
    input.dispatchEvent(new Event('input', { bubbles: true }));
    expect(texts(el)).toEqual(['Created Model']);
    input.value = 'nothing like it';
    input.dispatchEvent(new Event('input', { bubbles: true }));
    flush();
    expect(el.textContent).toContain('Nothing matches the filter.');
    input.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    expect(log.query.value).toBe('');
    expect(texts(el)).toHaveLength(4);
  });

  it('shows an entry’s code, a repeat’s count and its action, which the app runs (log §3)', () => {
    const log = new LogModel();
    const ran: string[] = [];
    const el = document.createElement('div');
    document.body.append(el);
    render(() => <LogView log={log} onAction={(a, e) => ran.push(`${a.command} ${e.text}`)} />, el);
    const e = log.write({
      text: 'Could not load 1XYZ',
      kind: 'error',
      code: 'struct.data.not-found',
      detail: 'Check the id.',
      action: { label: 'Retry', command: 'data.load-entry' },
    });
    log.write({ text: 'plain' });
    log.flush();
    log.repeat(e.id);
    log.repeat(e.id);
    log.flush();
    tick();
    const [failed, plain] = shownInOrder(el, '[data-kind]');
    expect(failed.textContent).toContain('Check the id. · struct.data.not-found');
    expect(failed.textContent).toContain('×3');
    const retry = [...failed.querySelectorAll('button')].find((b) => b.textContent === 'Retry')!;
    expect(retry.hidden).toBe(false);
    retry.click();
    expect(ran).toEqual(['data.load-entry Could not load 1XYZ']);
    // none of it on a plain entry
    expect(plain.textContent).not.toContain('×');
    expect([...plain.querySelectorAll('button')].filter((b) => !b.hidden).map((b) => b.textContent)).toEqual(['']);
  });

  it('a few icons in the toolbar (All, Errors, Warnings, Info), each with its count; the rest under More filters', () => {
    const log = new LogModel();
    const { el } = mount(log);
    log.write({ text: 'a', kind: 'error' });
    log.write({ text: 'b', kind: 'error' });
    log.write({ text: 'c', kind: 'warning' });
    log.write({ text: 'd', kind: 'success', source: 'data' });
    log.flush();
    flush();
    const toolbar = el.querySelector<HTMLElement>('[role=toolbar]')!;
    const names = [...toolbar.querySelectorAll('button')].map((b) => b.getAttribute('aria-label'));
    expect(names).toEqual(['All', 'Errors 2', 'Warnings 1', 'Info', 'More filters']);
    // the counts: beside the icon, and in the tooltip; none at none
    expect(button(toolbar, 'Errors').textContent).toBe('2');
    expect(button(toolbar, 'Errors').getAttribute('data-tip')).toBe('Show the errors (2)');
    expect(button(toolbar, 'Warnings').textContent).toBe('1');
    expect(button(toolbar, 'Info').textContent).toBe('');
    expect(button(toolbar, 'Info').getAttribute('data-tip')).toBe('Show the info messages');
    expect(button(toolbar, 'All').getAttribute('data-tip')).toBe('Show everything (4)');
    log.write({ text: 'e', kind: 'error' });
    log.flush();
    flush();
    expect(button(toolbar, 'Errors').textContent).toBe('3');
    // the rest: the other kinds, then Messages and a source each, named
    expect(button(toolbar, 'More filters').getAttribute('aria-expanded')).toBe('false');
    const menu = more(el);
    expect(button(toolbar, 'More filters').getAttribute('aria-expanded')).toBe('true');
    // the shared menu: no title (the button says it), checkable rows with their state, the sources a group of their own
    expect(menu.querySelector('[class*="title"]')).toBeNull();
    const rows = [...menu.querySelectorAll<HTMLElement>('[role^=menuitem]')];
    expect(rows.map((r) => r.querySelector('[class*="label"]')?.textContent)).toEqual([
      'Success',
      'Debug',
      'Messages',
      'data',
    ]);
    expect(rows.map((r) => r.getAttribute('role'))).toEqual(Array(4).fill('menuitemcheckbox'));
    expect(rows.map((r) => r.getAttribute('aria-checked'))).toEqual(['false', 'false', 'false', 'false']);
    expect(menu.querySelectorAll('[role=separator]')).toHaveLength(1);
    // no count at the row's end (a key's place): its check shows instead
    expect(row(menu, 'Success')!.querySelector('kbd')).toBeNull();
    row(menu, 'Success')!.click();
    flush();
    expect(row(more(el), 'Success')!.getAttribute('aria-checked')).toBe('true');
    expect(row(more(el), 'Success')!.querySelector('svg')).not.toBeNull();
  });

  it('each filter shows its kind: Errors, Warnings, Info; Success and Debug from the menu', () => {
    const log = new LogModel();
    const { el } = mount(log);
    for (const kind of ['info', 'success', 'warning', 'error', 'debug'] as const) log.write({ text: kind, kind });
    log.flush();
    const only = (open: () => void, kinds: string[]) => {
      open();
      expect(texts(el)).toEqual(kinds);
      pick(el, 'All');
      expect(texts(el)).toHaveLength(5);
    };
    only(() => pick(el, 'Errors'), ['error']);
    only(() => pick(el, 'Warnings'), ['warning']);
    only(() => pick(el, 'Info'), ['info']);
    only(() => pickMore(el, 'Success'), ['success']);
    only(() => pickMore(el, 'Debug'), ['debug']);
    // toggles combine across the toolbar and the menu
    pick(el, 'Errors');
    pickMore(el, 'Success');
    expect(texts(el)).toEqual(['success', 'error']);
    expect(button(el, 'More filters').getAttribute('aria-pressed')).toBe('true');
  });

  it('a press on More filters while its menu is open closes it (the press is not outside: no close-then-reopen)', async () => {
    const log = new LogModel();
    const { el } = mount(log);
    more(el);
    await new Promise((r) => setTimeout(r, 0));
    const b = button(el, 'More filters');
    b.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true, composed: true }));
    b.dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true, detail: 1 }));
    flush();
    expect(document.querySelector('[role=menu]')).toBeNull();
    expect(b.getAttribute('aria-expanded')).toBe('false');
  });

  it('the menu closes on Escape (the focus back on its button) and on a press outside (the shared rule)', async () => {
    const log = new LogModel();
    const { el } = mount(log);
    more(el);
    await new Promise((r) => setTimeout(r, 0));
    document.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    flush();
    expect(document.querySelector('[role=menu]')).toBeNull();
    expect(document.activeElement).toBe(button(el, 'More filters'));
    more(el);
    await new Promise((r) => setTimeout(r, 0));
    const outside = document.createElement('div');
    document.body.append(outside);
    outside.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true, composed: true }));
    flush();
    expect(document.querySelector('[role=menu]')).toBeNull();
  });

  it('tells a person’s filter to `onFilter` (the app keeps it), not one set otherwise (a status line’s)', () => {
    const log = new LogModel();
    const kept: LogFilter[] = [];
    const { el } = mount(log, kept);
    log.write({ text: 'x', source: 'data' });
    log.flush();
    flush();
    pick(el, 'Errors');
    pick(el, 'Warnings');
    pickMore(el, 'data');
    pick(el, 'All');
    log.setFilter({ kinds: ['warning', 'error'] });
    expect(kept).toEqual([
      { kinds: ['error'] },
      { kinds: ['warning', 'error'] },
      { kinds: ['warning', 'error'], source: 'data' },
      {},
    ]);
  });

  it('a kept filter on a source that writes nothing now shows in the menu, checked, so it can be cleared', () => {
    const log = new LogModel();
    log.setFilter({ kinds: ['error'], source: 'gone' });
    const { el } = mount(log);
    log.write({ text: 'x', kind: 'error' });
    log.flush();
    flush();
    expect(button(el, 'More filters').getAttribute('aria-pressed')).toBe('true');
    const menu = more(el);
    expect(row(menu, 'gone')!.getAttribute('aria-checked')).toBe('true');
    row(menu, 'gone')!.click();
    flush();
    expect(log.filter.value).toEqual({ kinds: ['error'] });
    expect(texts(el)).toEqual(['x']);
    // cleared, it is gone from the menu (nothing writes it)
    expect(row(more(el), 'gone')).toBeUndefined();
  });

  describe('an entry whole (log §3)', () => {
    const three = () => {
      const log = new LogModel();
      const { el } = mount(log);
      const [a, b, c] = ['one', 'two', 'three'].map((text) =>
        log.write({ text, detail: `${text} in full`, code: `c.${text}`, source: 'Plugin' }),
      );
      log.flush();
      tick();
      const line = (id: number) => el.querySelector<HTMLElement>(`[data-log-entry="${id}"]`)!;
      const open = (id: number) => line(id).querySelector<HTMLButtonElement>('button')!;
      const whole = () => el.querySelector<HTMLElement>('[data-log-whole]');
      const key = (k: string) => {
        document.activeElement!.dispatchEvent(
          new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true }),
        );
        tick();
      };
      return { log, el, a, b, c, line, open, whole, key };
    };

    it('each row carries its entry’s id, also as the rows are pointed at others', () => {
      const t = three();
      expect(shownInOrder(t.el, '[data-log-entry]').map((r) => Number(r.dataset.logEntry))).toEqual([
        t.a.id,
        t.b.id,
        t.c.id,
      ]);
      t.log.setQuery('two');
      tick();
      expect(shownInOrder(t.el, '[data-log-entry]').map((r) => Number(r.dataset.logEntry))).toEqual([t.b.id]);
    });

    it('read from elsewhere takes the focus once; Escape gives it back there, or to the row when that is gone', () => {
      const t = three();
      const from = document.createElement('button');
      document.body.append(from);
      for (const gone of [false, true]) {
        from.focus();
        t.log.read(t.a.id, () => {
          if (gone) return false;
          from.focus();
          return true;
        });
        tick();
        expect(document.activeElement).toBe(t.whole());
        // named, and its words after its name
        const words = t.whole()!.getAttribute('aria-describedby')!.split(' ');
        expect(words.map((id) => document.getElementById(id)!.textContent)).toEqual(['one', 'one in full']);
        // once: another entry logged leaves the focus where the person went on
        button(t.whole()!, 'Close').focus();
        t.log.write({ text: 'more' });
        t.log.flush();
        tick();
        expect(document.activeElement).toBe(button(t.whole()!, 'Close'));
        t.key('Escape');
        expect(t.whole()).toBeNull();
        expect(document.activeElement).toBe(gone ? t.open(t.a.id) : from);
      }
    });

    describe('the focus in it never falls to the page, whatever ends it', () => {
      const ends: Record<string, (t: ReturnType<typeof three>) => void> = {
        cleared: (t) => t.log.clear(),
        'closed by the app': (t) => t.log.read(undefined),
        'closed by its ✕': (t) => button(t.whole()!, 'Close').click(),
        'dropped by the bound': (t) => {
          for (let i = 0; i < 400; i++) t.log.write({ text: `more ${i}` });
          t.log.flush();
        },
        'closed while the filter hides it': (t) => {
          t.log.setQuery('two');
          tick();
          button(t.whole()!, 'Close').click();
        },
      };
      for (const [how, end] of Object.entries(ends)) {
        for (const back of ['there', 'gone', 'none'] as const) {
          it(`${how}, what opened it ${back}`, () => {
            const t = three();
            const from = document.createElement('button');
            document.body.append(from);
            const to = () => (back === 'there' ? (from.focus(), true) : false);
            t.log.read(t.a.id, ...(back === 'none' ? [] : [to]));
            tick();
            button(t.whole()!, 'Close').focus();
            end(t);
            tick();
            expect(t.whole()).toBeNull();
            const row = t.log.filtered.value.some((e) => e.id === t.a.id) ? t.open(t.a.id) : undefined;
            expect(document.activeElement).toBe(
              back === 'there' ? from : (row ?? t.el.querySelector<HTMLElement>('[role=log]')),
            );
          });
        }
      }

      it('a focus elsewhere stays there', () => {
        const t = three();
        t.log.read(t.a.id);
        tick();
        const search = t.el.querySelector('input')!;
        search.focus();
        t.log.clear();
        tick();
        expect(document.activeElement).toBe(search);
      });
    });

    it('a view made after the read (its code still loading) gives the entry the focus as it comes', () => {
      const log = new LogModel();
      const e = log.write({ text: 'late' });
      log.flush();
      log.read(e.id, () => false);
      const { el } = mount(log);
      tick();
      expect(document.activeElement).toBe(el.querySelector('[data-log-whole]'));
    });

    it('each toggle’s name has what is seen on it (its count)', async () => {
      const t = three();
      t.log.write({ text: 'four', kind: 'error' });
      t.log.flush();
      tick();
      expect(await axeViolations(t.el.querySelector<HTMLElement>('[role=toolbar]')!)).toBe('');
    });

    it('a press on the row’s text (mouse, touch) opens it under the list; again, or its ✕, closes it', () => {
      const t = three();
      t.line(t.b.id).querySelector<HTMLElement>('[data-tip-part]')!.click();
      tick();
      expect(t.whole()!.textContent).toContain('two in full');
      expect(t.whole()!.textContent).toContain('c.two · Plugin');
      expect(t.open(t.b.id).getAttribute('aria-expanded')).toBe('true');
      expect(t.open(t.b.id).getAttribute('aria-controls')).toBe(t.whole()!.id);
      expect(t.open(t.a.id).getAttribute('aria-expanded')).toBe('false');
      t.line(t.b.id).querySelector<HTMLElement>('[data-tip-part]')!.click();
      tick();
      expect(t.whole()).toBeNull();
      t.line(t.a.id).click();
      tick();
      const close = button(t.whole()!, 'Close');
      close.focus();
      close.click();
      tick();
      expect(t.whole()).toBeNull();
      expect(document.activeElement).toBe(t.open(t.a.id));
    });

    it('by keyboard: one Tab stop, the newest; the arrows go between rows and what is read goes along; Escape closes', () => {
      const t = three();
      const stops = () =>
        [...t.el.querySelectorAll<HTMLElement>('[data-log-entry] button[tabindex="0"]')].map((b) =>
          Number(b.closest<HTMLElement>('[data-log-entry]')!.dataset.logEntry),
        );
      expect(stops()).toEqual([t.c.id]);
      t.open(t.c.id).focus();
      t.key('ArrowUp');
      expect(document.activeElement).toBe(t.open(t.b.id));
      expect(stops()).toEqual([t.b.id]);
      expect(t.whole()).toBeNull();
      t.open(t.b.id).click();
      tick();
      t.key('Home');
      expect(document.activeElement).toBe(t.open(t.a.id));
      expect(t.whole()!.textContent).toContain('one in full');
      expect([...t.el.querySelectorAll<HTMLElement>('[data-reading]')].map((x) => Number(x.dataset.logEntry))).toEqual([
        t.a.id,
      ]);
      t.key('ArrowUp');
      expect(document.activeElement).toBe(t.open(t.a.id));
      t.key('End');
      expect(t.whole()!.textContent).toContain('three in full');
      t.key('Escape');
      expect(t.whole()).toBeNull();
      expect(document.activeElement).toBe(t.open(t.c.id));
    });

    it('is said once: the row’s button has all its words, its text is not read again; what is read is no live region', async () => {
      const t = three();
      expect(t.open(t.a.id).getAttribute('aria-label')).toMatch(/^one\. one in full · c\.one · Plugin/);
      expect(t.line(t.a.id).querySelector('[data-tip-part]')!.closest('[aria-hidden="true"]')).not.toBeNull();
      t.open(t.a.id).click();
      tick();
      expect(t.whole()!.closest('[aria-live]')).toBeNull();
      expect(t.whole()!.querySelector('[aria-live]')).toBeNull();
      expect(await axeViolations(t.el.querySelector('[role=log]')!)).toBe('');
      expect(await axeViolations(t.whole()!)).toBe('');
    });

    it('follows its entry in place (a repeat), and goes with it (cleared)', () => {
      const t = three();
      t.log.read(t.a.id);
      tick();
      const was = t.whole();
      t.log.repeat(t.a.id);
      t.log.flush();
      tick();
      expect(t.whole()).toBe(was);
      expect(was!.textContent).toContain('Written 2 times');
      t.log.clear();
      tick();
      expect(t.whole()).toBeNull();
    });
  });

  it('says when nothing is logged yet', () => {
    const { el } = mount(new LogModel());
    flush();
    expect(el.textContent).toContain('Nothing is logged yet.');
  });

  it('speaks the app’s words', () => {
    const el = document.createElement('div');
    document.body.append(el);
    const dispose = render(
      () => (
        <LogView
          log={new LogModel()}
          labels={{
            empty: 'Rien encore.',
            all: 'Tout',
            kind: { ...DefaultLogViewLabels.kind, error: { label: 'Erreurs', tip: 'Les erreurs' } },
          }}
        />
      ),
      el,
    );
    flush();
    expect(el.textContent).toContain('Rien encore.');
    expect(el.querySelector('button[aria-label="Tout"]')).not.toBeNull();
    expect(el.querySelector('button[aria-label="Erreurs"]')?.getAttribute('data-tip')).toBe('Les erreurs');
    dispose();
  });

  it('is accessible (axe): empty, and with entries filtered', async () => {
    const log = new LogModel();
    const { el } = mount(log);
    flush();
    expect(await axeViolations(el)).toBe('');
    log.write({ text: 'loaded', source: 'Plugin' });
    log.write({ text: 'failed', kind: 'error', source: 'Plugin', detail: 'no such file' });
    tick();
    pick(el, 'Errors');
    tick();
    expect(await axeViolations(el)).toBe('');
  });
});
