/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { deepActiveElement, flush, render } from '../../../dom/index.js';
import { flushAnnouncements } from '../../../dom/announce.js';
import { announcerRegion } from '../../../testing/announcer.js';
import type { CommandDefinition } from '../../types.js';
import {
  CommandMenu,
  type CommandMenuLabels,
  type CommandMenuProps,
  DefaultCommandMenuLabels,
  DefaultFindLabels,
  type FindAnswer,
  type FindLabels,
  type FindScope,
  type FindSource,
} from '../command-menu.js';
import { type FindModule, findLoader } from '../find-load.js';
import { LazyMenu } from '../lazy-menu.js';
import { LoadOnce } from '../../../load-once.js';
import { manager, mount } from './fixture.js';

// One search box for the command list and find (commands §5.1, §5.6): the same input whoever lists, true counts, rows
// that come late, the mode a state an app sets, every word a label, no key lost while find's code loads.

beforeAll(async () => void (await findLoader.load()));
beforeEach(() => vi.useFakeTimers());
afterEach(async () => {
  vi.useRealTimers();
  document.body.innerHTML = '';
});

const command = (id: string, title: string, run: () => void = () => {}): CommandDefinition<object> => ({
  id,
  title,
  category: 'Test',
  run: () => {
    run();
    return {};
  },
});
const answers = (...names: string[]): FindAnswer[] => names.map((n) => ({ id: n, label: n }));

/** A source that answers when told to. */
function slow(id: string, extra: Partial<FindSource> = {}) {
  const asked: string[] = [];
  let answer: (a: FindAnswer[], count?: number) => void = () => {};
  let fail: (e: Error) => void = () => {};
  const source: FindSource = {
    id,
    title: id,
    search: (q) => {
      asked.push(q);
      return new Promise((resolve, reject) => {
        answer = (a, count) => resolve({ answers: a, ...(count ? { count } : {}) });
        fail = reject;
      });
    },
    ...extra,
  };
  const settle = async () => {
    await vi.advanceTimersByTimeAsync(0);
    flush();
  };
  return {
    source,
    asked,
    answer: async (a: FindAnswer[], count?: number) => (answer(a, count), settle()),
    fail: async (e: Error) => (fail(e), settle()),
  };
}

const now = (names: string[], extra: Partial<FindSource> = {}): FindSource => ({
  id: 'now',
  title: 'Now',
  search: (q) => ({ answers: answers(...names.filter((n) => n.includes(q))) }),
  ...extra,
});
const said = (el: HTMLElement) => {
  flushAnnouncements();
  return announcerRegion('polite', el.querySelector('[aria-modal="true"]') ?? undefined)?.lastElementChild?.textContent;
};
const captions = (el: HTMLElement) => [...el.querySelectorAll('[data-caption]')].map((c) => c.textContent);
const highlighted = (el: HTMLElement) => el.querySelector('[role=option][aria-selected=true]')?.textContent;
const wait = async (ms: number) => {
  await vi.advanceTimersByTimeAsync(ms);
  flush();
};

describe('one box', () => {
  it('the list and find are typed in the same input: the focus and the caret stay as one takes over from the other', async () => {
    const t = mount({ manager: manager(), find: { sources: [now(['ab'], { prefix: '/' })], pick: vi.fn() } });
    await wait(0);
    const { input } = t;
    const box = input();
    expect(deepActiveElement()).toBe(box);
    t.type('/a');
    expect(input()).toBe(box);
    expect(box.getAttribute('aria-label')).toBe('Find');
    expect(deepActiveElement()).toBe(box);
    t.type('a');
    expect(input()).toBe(box);
    expect(box.getAttribute('aria-label')).toBe('Command');
    expect(box.value).toBe('a');
  });

  it('what a source answers at once as its mode opens is said too', () => {
    const t = mount({ manager: manager(), find: { sources: [now(['ab', 'ac'], { prefix: '/' })], pick: vi.fn() } });
    t.type('/a');
    expect(said(t.container)).toBe('2 found');
  });
});

describe('rows that come late', () => {
  it('a `listed` source’s answers come under the commands’, which never wait; the count said is the whole', async () => {
    const s = slow('Files', { listed: true });
    const pick = vi.fn();
    const t = mount({
      manager: manager([command('a', 'Alpha'), command('b', 'Alphabet')]),
      find: { sources: [s.source], pick },
    });
    t.type('alpha');
    expect(t.rows()).toHaveLength(2);
    expect(s.asked).toEqual(['alpha']);
    t.key('ArrowDown');
    expect(highlighted(t.container)).toContain('Alphabet');
    await s.answer(answers('alpha.txt', 'alpha.md'), 40);
    expect(t.rows()).toHaveLength(4);
    expect(captions(t.container)).toEqual(['Files40']);
    expect(highlighted(t.container)).toContain('Alphabet');
    await wait(500);
    expect(said(t.container)).toBe('42 results');
    t.key('ArrowDown');
    t.key('Enter');
    expect(pick).toHaveBeenCalledWith(expect.objectContaining({ id: 'alpha.txt' }), s.source);
    expect(t.closed()).toBe(1);
  });

  it('nothing found is said and shown only once the sources answered; an Enter meanwhile waits for them', async () => {
    const s = slow('Files', { listed: true });
    const pick = vi.fn();
    const t = mount({ manager: manager([command('a', 'Alpha')]), find: { sources: [s.source], pick } });
    const list = () => t.container.querySelector('[role=listbox]')?.textContent;
    t.type('zz');
    expect(list()).toBe('Searching…');
    await wait(500);
    expect(said(t.container)).toBe('Searching…');
    await s.answer([]);
    await wait(500);
    expect(list()).toBe('Nothing matches.');
    expect(said(t.container)).toBe('Nothing matches.');
    t.type('zzz');
    t.key('Enter');
    expect(pick).not.toHaveBeenCalled();
    await s.answer(answers('zzz.txt'));
    expect(pick).toHaveBeenCalledWith(expect.objectContaining({ id: 'zzz.txt' }), s.source);
  });

  it('a source that fails says why under its caption, and the commands stay', async () => {
    const s = slow('Files', { listed: true });
    const t = mount({ manager: manager([command('a', 'Alpha')]), find: { sources: [s.source], pick: vi.fn() } });
    t.type('al');
    await s.fail(new Error('Offline'));
    expect(t.rows()).toHaveLength(1);
    expect(t.container.querySelector('[data-find-error]')?.textContent).toBe('Offline');
    await wait(500);
    expect(said(t.container)).toBe('1 result. Files: Offline');
  });

  it('a count is of what answered this text: until all did it is searching, and a caption gives none', async () => {
    const s = slow('Files', { listed: true });
    const t = mount({ manager: manager([command('a', 'Alpha')]), find: { sources: [s.source], pick: vi.fn() } });
    t.type('alp');
    await s.answer(answers('alp.txt', ...'123456789'), 40);
    await wait(500);
    expect(said(t.container)).toBe('41 results');
    expect(t.container.querySelector('[data-show-all]')).not.toBeNull();
    t.type('alpzz');
    expect(captions(t.container)).toEqual(['Files']);
    expect(t.container.querySelector('[data-show-all]')).toBeNull();
    await wait(500);
    expect(captions(t.container)).toEqual(['FilesSearching…']);
    await wait(300);
    expect(said(t.container)).toBe('Searching…');
    await s.answer(answers('alpzz.txt'));
    await wait(500);
    expect(captions(t.container)).toEqual(['Files1']);
    expect(said(t.container)).toBe('1 result');
  });

  it('a source that failed with nothing else found is said as it is shown', async () => {
    const s = slow('Files', { listed: true });
    const t = mount({ manager: manager(), find: { sources: [s.source], pick: vi.fn() } });
    t.type('zz');
    await s.fail(new Error('Offline'));
    await wait(500);
    expect(t.container.querySelector('[role=listbox]')?.textContent).not.toContain('Nothing matches.');
    expect(said(t.container)).toBe('Files: Offline');
  });

  it('a source that answers what is no answer failed: the search ends', async () => {
    const bad = { id: 'bad', title: 'Bad', search: () => Promise.resolve(undefined as never) } satisfies FindSource;
    const t = mount({ manager: manager(), find: { sources: [bad], pick: vi.fn() }, findMode: true });
    t.type('a');
    await wait(0);
    expect(t.container.querySelector('[data-find-error]')).not.toBeNull();
    expect(said(t.container)).toMatch(/^Bad: /);
  });

  it('the highlighted row gone, the first is, not the one in its place', async () => {
    const s = slow('Slow');
    const sources = [now(['ab', 'ac', 'ad']), s.source];
    const t = mount({ manager: manager(), find: { sources, pick: vi.fn() }, findMode: true });
    t.type('a');
    await s.answer(answers('a1', 'a2', 'a3'));
    t.type('ab');
    for (let i = 0; i < 2; i++) t.key('ArrowDown');
    expect(highlighted(t.container)).toBe('a2');
    await s.answer(answers('ab1', 'ab2', 'ab3'));
    expect(highlighted(t.container)).toBe('ab');
  });

  it('rows whose ids run together the same are different rows', async () => {
    const group = (id: string, name: string) => ({ id, title: id, answers: answers(name) });
    for (const [one, other] of [
      [group('a', 'bc'), group('ab', 'c')],
      [group('a', 'b:c'), group('a:b', 'c')],
    ]) {
      const s = slow('Slow');
      const two: FindSource = { id: 'two', title: 'Two', search: () => [one, other] };
      const pick = vi.fn();
      const t = mount({ manager: manager(), find: { sources: [s.source, two], pick }, findMode: true });
      t.type('a');
      t.key('ArrowDown');
      await s.answer(answers('first'));
      t.key('Enter');
      expect(pick).toHaveBeenCalledWith(expect.objectContaining({ id: 'c' }), two);
    }
  });

  it('Show all of one source stays as another, its id the start of the first’s, answers', async () => {
    const s = slow('a');
    const many = now(
      [...'123456789'].map((n) => `x${n}`),
      { id: 'a:b' },
    );
    const t = mount({ manager: manager(), find: { sources: [s.source, many], pick: vi.fn() }, findMode: true });
    t.type('x');
    t.container.querySelector<HTMLElement>('[data-show-all]')!.click();
    flush();
    expect(t.options()).toHaveLength(9);
    await s.answer(answers('x'));
    expect(t.container.querySelector('[data-show-all]')).toBeNull();
  });

  it('Show all in the list keeps the highlight at its place', () => {
    const many = now(
      [...'123456789'].map((n) => `x${n}`),
      { listed: true },
    );
    const t = mount({ manager: manager(), find: { sources: [many], pick: vi.fn() } });
    t.type('x');
    t.key('ArrowUp');
    expect(highlighted(t.container)).toBe('Show all 9');
    t.key('Enter');
    expect(highlighted(t.container)).toBe('x9');
  });

  it('a source not `listed` is not asked by the list', () => {
    const s = slow('Files', { prefix: '/' });
    const t = mount({ manager: manager(), find: { sources: [s.source], pick: vi.fn() } });
    t.type('a');
    expect(s.asked).toEqual([]);
  });

  it('in find a slow source does not hold a fast one’s answers: its own come later, the highlighted row stays so', async () => {
    const s = slow('Slow');
    const pick = vi.fn();
    const fast = now(['ab', 'ac']);
    const t = mount({ manager: manager(), find: { sources: [s.source, fast], pick }, findMode: true });
    t.type('a');
    expect(captions(t.container)).toEqual(['Now2']);
    // after a while its caption says that it still searches
    await wait(400);
    expect(captions(t.container)).toEqual(['SlowSearching…', 'Now2']);
    t.key('ArrowDown');
    expect(highlighted(t.container)).toBe('ac');
    await s.answer(answers('xa', 'ya', 'za'));
    expect(captions(t.container)).toEqual(['Slow3', 'Now2']);
    expect(highlighted(t.container)).toBe('ac');
    expect(t.input().getAttribute('aria-activedescendant')).toBe(t.options()[4].id);
    expect(said(t.container)).toBe('5 found');
    t.key('Enter');
    expect(pick).toHaveBeenCalledWith(expect.objectContaining({ id: 'ac' }), fast);
  });

  it('an Enter on an answer there is picks it, a source still searching or not', () => {
    const s = slow('Slow');
    const pick = vi.fn();
    const t = mount({ manager: manager(), find: { sources: [s.source, now(['ab'])], pick }, findMode: true });
    t.type('a');
    t.key('Enter');
    expect(pick).toHaveBeenCalledWith(expect.objectContaining({ id: 'ab' }), expect.anything());
  });
});

describe('the mode is a state', () => {
  function open(mode: State<FindScope | undefined>, commands: CommandDefinition<object>[] = []) {
    const sources = [now(['ab']), now(['ab'], { id: 'other', title: 'Other' })];
    return mount({ manager: manager(commands), find: { sources, pick: vi.fn() }, findMode: mode });
  }
  it('the app moves the open menu to find and back, the box empty', () => {
    const mode = new State<FindScope | undefined>(undefined);
    const t = open(mode);
    t.type('something');
    mode.set('other');
    flush();
    expect(t.input().getAttribute('aria-label')).toBe('Find');
    expect(t.input().getAttribute('placeholder')).toBe('Find in Other');
    expect(t.input().value).toBe('');
    mode.set(true);
    flush();
    expect(t.input().getAttribute('placeholder')).toBe('Find');
    mode.set(undefined);
    flush();
    expect(t.input().getAttribute('aria-label')).toBe('Command');
    expect(t.closed()).toBe(0);
  });

  it('a command of the menu that asks for find leaves it open, in find; ⌫ goes back and clears the state', async () => {
    const mode = new State<FindScope | undefined>(undefined);
    const t = open(mode, [command('find', 'Find things', () => mode.set(true))]);
    t.type('find');
    t.key('Enter');
    await wait(0);
    expect(t.closed()).toBe(0);
    expect(t.input().getAttribute('aria-label')).toBe('Find');
    expect(t.input().value).toBe('');
    t.key('Backspace');
    expect(mode.value).toBeUndefined();
    expect(t.input().getAttribute('aria-label')).toBe('Command');
    // and again
    t.type('find');
    t.key('Enter');
    await wait(0);
    expect(t.input().getAttribute('aria-label')).toBe('Find');
  });

  it('set at the start, the menu opens there', () => {
    const t = open(new State<FindScope | undefined>('now'));
    expect(t.input().getAttribute('placeholder')).toBe('Find in Now');
  });
});

describe('words', () => {
  /** Each word of a label marked, so that one written in the code shows. */
  const marked = <T extends object>(labels: T): T =>
    Object.fromEntries(
      Object.entries(labels).map(([k, v]) => [
        k,
        typeof v === 'function' ? (...a: unknown[]) => `«${k}»${a.filter((x) => x !== undefined).join('')}` : `«${k}»`,
      ]),
    ) as T;
  const words = (el: HTMLElement) => {
    const out: string[] = [];
    const add = (t: string | null | undefined) => {
      // the labels, the test's own names (all in capitals), the keys
      const rest = (t ?? '').replace(/«\w+»/g, '').replace(/\b(?:esc|tab|true|false|Ctrl)\b/g, '');
      if (/[a-z]{2,}/.test(rest)) out.push(t!);
    };
    for (const n of el.querySelectorAll('*')) {
      for (const c of n.childNodes) if (c.nodeType === Node.TEXT_NODE) add(c.textContent);
      for (const a of ['aria-label', 'placeholder', 'title', 'aria-description', 'data-tip']) add(n.getAttribute(a));
    }
    return out;
  };
  it('every word of the list, of `?`, of find and of an open command is a label', async () => {
    const labels = marked<CommandMenuLabels>(DefaultCommandMenuLabels);
    const findLabels = marked<FindLabels>(DefaultFindLabels);
    const m = manager([
      { ...command('A', 'AA'), category: 'CC', priority: () => 1, shortcut: { key: 'k', mod: true } },
      { ...command('B', 'BB'), category: 'CC', group: 'G' },
      {
        ...command('D', 'DD'),
        category: 'CC',
        action: 'RUN',
        view: { title: 'VV', open: () => {} },
        params: () => ({
          w: PD.Text('', { label: 'WW' }),
          s: PD.Select('X', PD.arrayToOptions(['X', 'Y']), { label: 'SS' }),
          g: PD.Group({ f: PD.Boolean(false, { label: 'FF' }) }, { isFlat: true, label: 'GG' }),
        }),
      },
    ]);
    const assistant = { ready: () => true, propose: () => undefined, ask: () => {}, setup: () => {} };
    const t = mount({
      manager: m,
      labels,
      help: () => {},
      assistant,
      find: { sources: [now(['ZZ'], { title: 'NOW', prefix: '/' })], pick: vi.fn(), menu: vi.fn(), labels: findLabels },
    });
    for (const text of ['', 'A', 'QQ', '?', '/', '/Z', '/Q']) {
      t.type(text);
      expect(words(t.container), `after “${text}”`).toEqual([]);
    }
    t.type('A');
    await wait(500);
    expect(said(t.container)).toBe('«results»1');
    t.type('');
    m.open('D', { shows: true });
    flush();
    expect(t.container.textContent).toContain('«options»');
    expect(words(t.container)).toEqual([]);
  });
});

describe('a menu whose code loads at the first open (§5.8)', () => {
  const View = (p: CommandMenuProps) => <CommandMenu {...p} />;
  function open() {
    const opened = new State<object | undefined>(undefined);
    let come: () => void = () => {};
    let fail: (e: Error) => void = () => {};
    let loads = 0;
    const view = new LoadOnce(() => {
      loads++;
      return new Promise<typeof View>((resolve, reject) => {
        come = () => resolve(View);
        fail = reject;
      });
    });
    const host = document.createElement('div');
    const before = document.createElement('textarea');
    document.body.append(before, host);
    let closes = 0;
    const close = () => {
      closes++;
      opened.set(undefined);
    };
    const dispose = render(
      () => (
        <LazyMenu opened={opened} view={view} label="Search" onClose={close}>
          {(_, V, typed) => <V manager={manager([command('a', 'Alpha')])} onClose={close} initial={typed} />}
        </LazyMenu>
      ),
      host,
    );
    before.focus();
    const start = async () => {
      opened.set({});
      await wait(0);
    };
    return {
      opened,
      host,
      before,
      start,
      come: () => (come(), wait(0)),
      fail: (e: Error) => (fail(e), wait(0)),
      loads: () => loads,
      closes: () => closes,
      dispose,
    };
  }
  const combobox = (el: HTMLElement) => el.querySelector<HTMLInputElement>('input[role=combobox]');

  it('what is typed meanwhile is the menu’s, not the field’s that had the focus, which has it back', async () => {
    const t = open();
    await t.start();
    const field = deepActiveElement() as HTMLInputElement;
    expect(t.host.contains(field)).toBe(true);
    expect(field.getAttribute('aria-label')).toBe('Search');
    field.value = 'al';
    await t.come();
    expect(combobox(t.host)?.value).toBe('al');
    expect(deepActiveElement()).toBe(combobox(t.host));
    expect(field.isConnected).toBe(false);
    combobox(t.host)!.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }));
    flush();
    expect(deepActiveElement()).toBe(t.before);
    // there now: no field the next time
    await t.start();
    expect(combobox(t.host)?.value).toBe('');
    expect(t.loads()).toBe(1);
  });

  it('Escape before it is there closes it; a load that fails closes it, and the next open loads again', async () => {
    const t = open();
    await t.start();
    deepActiveElement()!.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    await wait(0);
    expect(t.opened.value).toBeUndefined();
    expect(deepActiveElement()).toBe(t.before);
    await t.start();
    await t.fail(new Error('offline'));
    expect(t.opened.value).toBeUndefined();
    expect(deepActiveElement()).toBe(t.before);
    await t.start();
    await t.come();
    expect(combobox(t.host)).not.toBeNull();
    expect(t.loads()).toBe(2);
  });

  it('an IME’s Escape in the field is its own', async () => {
    const t = open();
    await t.start();
    const field = deepActiveElement()!;
    field.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', isComposing: true, bubbles: true }));
    await wait(0);
    expect(t.opened.value).toBeDefined();
    expect(deepActiveElement()).toBe(field);
  });

  it('closed meanwhile, its code’s coming or failing changes nothing', async () => {
    for (const end of ['come', 'fail'] as const) {
      const t = open();
      await t.start();
      t.opened.set(undefined);
      await wait(0);
      expect(deepActiveElement()).toBe(t.before);
      await (end === 'come' ? t.come() : t.fail(new Error('offline')));
      expect(t.closes()).toBe(0);
      expect(t.host.querySelector('input')).toBeNull();
      expect(deepActiveElement()).toBe(t.before);
    }
  });

  it('its viewer removed meanwhile, the focus goes back and nothing is drawn', async () => {
    for (const end of ['come', 'fail'] as const) {
      const t = open();
      await t.start();
      t.dispose();
      expect(deepActiveElement()).toBe(t.before);
      await (end === 'come' ? t.come() : t.fail(new Error('offline')));
      expect(t.closes()).toBe(0);
      expect(t.host.childNodes).toHaveLength(0);
      expect(deepActiveElement()).toBe(t.before);
    }
  });
});

describe('an IME’s Escape (§5.1)', () => {
  it('ends its composition, not the menu: the list, find, the sentence', () => {
    const m = manager([
      { ...command('p', 'Put'), params: () => ({ w: PD.Text('', { label: 'Word' }) }) } as CommandDefinition<object>,
    ]);
    const t = mount({ manager: m, find: { sources: [now(['ab'], { prefix: '/' })], pick: vi.fn() } });
    const escapes = (el: Element) => {
      for (const init of [{ isComposing: true }, { key: 'Process' }])
        expect(t.key('Escape', init, el).defaultPrevented).toBe(false);
      expect(t.closed()).toBe(0);
    };
    escapes(t.input());
    t.type('/');
    escapes(t.input());
    t.type('');
    m.open('p', { shows: true });
    flush();
    escapes(t.container.querySelector('input')!);
  });
});

describe('while find’s code loads', () => {
  /** Find's code, loading until told. */
  async function loading(run: (l: { come(): Promise<void>; fail(): Promise<void>; again(): void }) => Promise<void>) {
    const module = await findLoader.load();
    let come: () => void = () => {};
    let fail: () => void = () => {};
    const again = () =>
      findLoader.reset(
        new Promise<FindModule>((resolve, reject) => {
          come = () => resolve(module);
          fail = () => reject(new Error('offline'));
        }),
      );
    again();
    try {
      await run({ come: () => (come(), wait(0)), fail: () => (fail(), wait(0)), again });
    } finally {
      findLoader.reset();
      await findLoader.load();
    }
  }
  const listed = (names: string[], extra: Partial<FindSource> = {}) => now(names, { listed: true, ...extra });
  const list = (el: HTMLElement) => el.querySelector('[role=listbox]')?.textContent;
  const alert = (el: HTMLElement) => el.querySelector('[role=alert]')?.textContent;

  it('the list is searching, said and shown, and an Enter waits for it, not taken by the assistant', () =>
    loading(async (l) => {
      const pick = vi.fn();
      const assistant = { ready: () => true, propose: () => undefined, ask: vi.fn(), setup: vi.fn() };
      const t = mount({ manager: manager(), assistant, find: { sources: [listed(['ab'])], pick } });
      t.type('a');
      expect(list(t.container)).toBe('Searching…');
      await wait(500);
      expect(said(t.container)).toBe('Searching…');
      t.key('Enter');
      expect(assistant.ask).not.toHaveBeenCalled();
      await l.come();
      expect(pick).toHaveBeenCalledWith(expect.objectContaining({ id: 'ab' }), expect.anything());
      expect(t.closed()).toBe(1);
    }));

  it('an Enter waits through a slow source too, and is left by the next text', () =>
    loading(async (l) => {
      const s = slow('Files', { listed: true });
      const pick = vi.fn();
      const t = mount({ manager: manager(), find: { sources: [s.source], pick } });
      t.type('a');
      t.key('Enter');
      t.type('ab');
      await l.come();
      await s.answer(answers('ab'));
      expect(pick).not.toHaveBeenCalled();
      t.type('abc');
      t.key('Enter');
      await s.answer(answers('abc'));
      expect(pick).toHaveBeenCalledTimes(1);
    }));

  it('a text no source is asked is not searching: the commands’ answer is all there is', () =>
    loading(async () => {
      const t = mount({
        manager: manager(),
        find: { sources: [listed(['ab'], { check: () => 'No' })], pick: vi.fn() },
      });
      t.type('a');
      expect(list(t.container)).toBe('Nothing matches.');
    }));

  it('failed, the list says so with its commands, and the next text tries again', () =>
    loading(async (l) => {
      const t = mount({
        manager: manager([command('a', 'Alpha')]),
        find: { sources: [listed(['alpha.txt'])], pick: vi.fn() },
      });
      t.type('al');
      await l.fail();
      expect(alert(t.container)).toBe(DefaultFindLabels.notLoaded);
      expect(t.rows()).toHaveLength(1);
      l.again();
      t.type('zz');
      expect(alert(t.container)).toBeUndefined();
      expect(list(t.container)).toBe('Searching…');
      await l.fail();
      expect(list(t.container)).toBe('');
      expect(alert(t.container)).toBe(DefaultFindLabels.notLoaded);
      l.again();
      t.type('alph');
      await l.come();
      expect(alert(t.container)).toBeUndefined();
      expect(t.rows()).toHaveLength(2);
    }));

  it('find itself is searching meanwhile', () =>
    loading(async (l) => {
      const t = mount({ manager: manager(), find: { sources: [now(['ab'])], pick: vi.fn() }, findMode: true });
      const seen = () => t.container.querySelector('[data-find-status]')?.textContent;
      expect(seen()).toBeUndefined();
      t.type('a');
      expect(seen()).toBe('Searching…');
      expect(said(t.container)).toBe('Searching…');
      await l.come();
      expect(seen()).toBeUndefined();
      expect(t.options()).toHaveLength(1);
    }));

  it('a menu closed, or its viewer removed, meanwhile: nothing is picked, drawn or thrown, the focus stays', () =>
    loading(async (l) => {
      for (const end of ['come', 'fail'] as const) {
        for (const findMode of [undefined, true] as const) {
          l.again();
          const before = document.createElement('button');
          document.body.append(before);
          before.focus();
          const pick = vi.fn();
          const search = vi.fn(() => ({ answers: answers('ab') }));
          const find = { sources: [listed([], { search })], pick };
          const t = mount({ manager: manager(), find, ...(findMode ? { findMode } : {}) });
          await wait(0);
          t.type('a');
          t.key('Enter');
          t.dispose();
          expect(deepActiveElement()).toBe(before);
          await l[end]();
          await wait(500);
          expect(search).not.toHaveBeenCalled();
          expect(pick).not.toHaveBeenCalled();
          expect(t.closed()).toBe(0);
          expect(t.container.textContent).toBe('');
          expect(deepActiveElement()).toBe(before);
        }
      }
    }));

  it('what is typed is kept, an Enter too; a load that fails says so and is tried again', async () => {
    const module = await findLoader.load();
    let come: (m: FindModule) => void = () => {};
    let fail: (e: Error) => void = () => {};
    findLoader.reset(
      new Promise<FindModule>((resolve, reject) => {
        come = resolve;
        fail = reject;
      }),
    );
    try {
      const pick = vi.fn();
      const t = mount({ manager: manager(), find: { sources: [now(['ab'], { prefix: '/' })], pick } });
      t.type('/a');
      expect(t.input().getAttribute('aria-label')).toBe('Find');
      expect(t.options()).toHaveLength(0);
      t.type('/ab');
      t.key('Enter');
      come(module);
      await wait(0);
      expect(pick).toHaveBeenCalledWith(expect.objectContaining({ id: 'ab' }), expect.anything());
      expect(t.closed()).toBe(1);
      t.dispose();

      findLoader.reset(new Promise<FindModule>((_, reject) => (fail = reject)));
      const u = mount({ manager: manager(), find: { sources: [now(['ab'], { prefix: '/' })], pick } });
      u.type('/a');
      fail(new Error('offline'));
      await wait(0);
      expect(u.container.querySelector('[role=alert]')?.textContent).toBe(DefaultFindLabels.notLoaded);
      findLoader.reset(Promise.resolve(module));
      u.type('/ab');
      await wait(0);
      expect(u.container.querySelector('[role=alert]')).toBeNull();
      expect(u.options()).toHaveLength(1);
    } finally {
      findLoader.reset();
      await findLoader.load();
    }
  });
});
