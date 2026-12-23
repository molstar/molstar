/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { flushAnnouncements } from '../../../dom/announce.js';
import { announcerRegion } from '../../../testing/announcer.js';
import { axeViolations } from '../../../testing/axe.js';
import type { CommandMenuFind, FindAnswer, FindGroup, FindSource } from '../command-menu.js';
import { manager, mount } from './fixture.js';
import { KeyPlatform } from '../../../keys/keys.js';
import { findLoader } from '../find-load.js';
import { FindStage } from '../_stories/find-stage.js';

// Find in the command menu (commands §5.6): a mode by a prefix or opened for it; the query in its own box, its hint or
// parse error under it; answers under a caption per source or group with counts, Show all past eight; a pick, a row's
// menu; the search debounced on the frame, the one before aborted, "Searching…" said meanwhile.

// find's code there already, as once a menu with sources was open
beforeAll(async () => void (await findLoader.load()));
beforeEach(() => vi.useFakeTimers());
afterEach(() => {
  vi.useRealTimers();
  document.body.innerHTML = '';
});

const Names = ['alpha', 'beta', 'gamma', 'delta', 'epsilon', 'zeta', 'eta', 'theta', 'iota', 'kappa'];
const answers = (q: string, of: string): FindAnswer[] =>
  Names.filter((n) => n.includes(q)).map((n) => ({ id: `${of}:${n}`, label: n, detail: of }));

/** A sync source, and an async one answering after `ms`, its searches counted and its aborts recorded. */
function sources(ms = 100) {
  const searched: string[] = [];
  const aborted: string[] = [];
  const files: FindSource = {
    id: 'files',
    title: 'Files',
    prefix: '/',
    hint: 'A file’s name',
    check: (q) => (q.startsWith('(') ? 'Unclosed (' : undefined),
    search: (q) => ({ answers: answers(q, 'file') }),
  };
  const symbols: FindSource = {
    id: 'symbols',
    title: 'Symbols',
    prefix: '@',
    search: (q, signal) =>
      new Promise<readonly FindGroup[]>((resolve) => {
        searched.push(q);
        const t = setTimeout(
          () =>
            resolve([
              { id: 'fn', title: 'Functions', answers: answers(q, 'fn') },
              { id: 'type', title: 'Types', answers: answers(q, 'type').slice(0, 2) },
            ]),
          ms,
        );
        signal.addEventListener('abort', () => {
          clearTimeout(t);
          aborted.push(q);
        });
      }),
  };
  return { files, symbols, searched, aborted };
}

function open(extra: Partial<CommandMenuFind> = {}, props: { initial?: string; findMode?: true | string } = {}) {
  const s = sources();
  const pick = vi.fn();
  const menu = vi.fn();
  const find: CommandMenuFind = { sources: [s.files, s.symbols], pick, menu, ...extra };
  const t = mount({ manager: manager(), find, ...props });
  /** Types as a person does: an input event, no frame yet. */
  const press = (text: string) => {
    t.input().value = text;
    t.input().dispatchEvent(new Event('input', { bubbles: true }));
    flush();
  };
  const captions = () => [...t.container.querySelectorAll('[data-caption]')].map((c) => c.textContent);
  const note = () => t.container.querySelector('[id$="-note"]');
  // what the announcer said last (dom §7)
  const status = () => {
    flushAnnouncements();
    // in the menu's modal (dom §7)
    return announcerRegion('polite', t.container.querySelector('[aria-modal="true"]') ?? undefined)?.lastElementChild
      ?.textContent;
  };
  return { ...t, ...s, pick, menu, press, captions, note, status };
}

describe('find in the command menu', () => {
  it('a source’s prefix opens its find mode: the box, its hint, the answers under a caption with its count', async () => {
    const t = open();
    t.type('/a');
    // the find mode's own box and list
    expect(t.input().getAttribute('aria-label')).toBe('Find');
    expect(t.input().value).toBe('/a');
    expect(t.input().getAttribute('placeholder')).toBe('Find in Files');
    expect(t.note()?.textContent).toBe('A file’s name');
    expect(t.captions()).toEqual(['Files9']);
    expect(t.options()).toHaveLength(9);
    expect(t.options().map((o) => o.textContent)[0]).toBe('alphafile');
    // the prefix gone: back to the commands
    t.type('');
    expect(t.input().getAttribute('aria-label')).toBe('Command');
  });

  it('before a query a find mode says what it finds, and lists nothing; the answers come under their captions', async () => {
    const t = open({}, { findMode: 'files' });
    expect(t.input().getAttribute('placeholder')).toBe('Find in Files');
    expect(t.note()?.textContent).toBe('A file’s name');
    expect(t.options()).toHaveLength(0);
    expect(t.captions()).toEqual([]);
    t.type('t');
    expect(t.captions()).toEqual(['Files6']);
    expect(t.note()?.textContent).toBe('A file’s name');
  });

  it('a parse error under the box, and no search; nothing found said', () => {
    const t = open();
    t.type('/(al');
    expect(t.note()?.textContent).toBe('Unclosed (');
    expect(t.note()?.hasAttribute('data-error')).toBe(true);
    expect(t.options()).toHaveLength(0);
    // fine again: the hint back; nothing found said
    t.type('/zzzz');
    expect(t.note()?.hasAttribute('data-error')).toBe(false);
    expect(t.note()?.textContent).toBe('A file’s name');
    expect(t.status()).toBe('Nothing found.');
  });

  it('nothing found is shown where the answers would be, until the query changes; not beside a source’s failure', async () => {
    const t = open();
    const nothing = () => t.container.querySelector('[data-find-status]')?.textContent;
    t.type('/a');
    expect(nothing()).toBeUndefined();
    t.type('/zzzz');
    expect(nothing()).toBe('Nothing found.');
    // neither once something is found, nor for an empty query or one that does not parse
    t.type('/a');
    expect(nothing()).toBeUndefined();
    t.type('/zzzz');
    t.type('/');
    expect(nothing()).toBeUndefined();
    t.type('/zzzz');
    t.type('/(');
    expect(nothing()).toBeUndefined();
    document.body.innerHTML = '';
    const down: FindSource = { id: 'down', title: 'Down', search: () => Promise.reject(new Error('Offline')) };
    const failed = open({ sources: [down] }, { findMode: true, initial: 'a' });
    await vi.advanceTimersByTimeAsync(20);
    flush();
    expect(failed.container.querySelector('[data-find-error]')?.textContent).toBe('Offline');
    expect(failed.container.querySelector('[data-find-status]')).toBeNull();
    // and it is what is said
    expect(failed.status()).toBe('Down: Offline');
  });

  it('what is seen is what is said: "Searching…" takes the place of "Nothing found." while the next search runs', async () => {
    const t = open();
    const seen = () => t.container.querySelector('[data-find-status]')?.textContent;
    t.type('@zzzz');
    await vi.advanceTimersByTimeAsync(120);
    flush();
    expect([seen(), t.status()]).toEqual(['Nothing found.', 'Nothing found.']);
    t.type('@eta');
    expect([seen(), t.status()]).toEqual(['Searching…', 'Searching…']);
    await vi.advanceTimersByTimeAsync(120);
    flush();
    expect(t.captions()).toEqual(['Functions4', 'Types2']);
    expect(seen()).toBeUndefined();
    // the answers before stay while the next search runs, without their counts: nothing is written under them
    t.type('@et');
    expect(t.status()).toBe('Searching…');
    expect(t.captions()).toEqual(['Functions', 'Types']);
    expect(seen()).toBeUndefined();
  });

  it('a source giving the first of many says how many there are: the caption, aloud, and its Show row', () => {
    const many: FindSource = {
      id: 'many',
      title: 'Many',
      search: () => ({ answers: answers('', 'many'), count: 1234 }),
    };
    const t = open({ sources: [many] }, { findMode: true });
    t.type('a');
    expect(t.captions()).toEqual(['Many1234']);
    expect(t.container.querySelector('[data-show-all]')?.textContent).toBe('Show 10 of 1234');
    expect(t.status()).toBe('1234 found');
  });

  it('find’s own hint ("Type to find.") only under an empty query; a source without one leaves the line empty', () => {
    const t = open({}, { findMode: true });
    expect(t.note()?.textContent).toBe('Type to find.');
    t.type('a');
    expect(t.note()?.textContent).toBe('');
    t.type('');
    expect(t.note()?.textContent).toBe('Type to find.');
    // a source without a hint (Symbols): its find mode as every source's
    t.type('@');
    expect(t.note()?.textContent).toBe('Type to find.');
    t.type('@e');
    expect(t.note()?.textContent).toBe('');
  });

  it('searches once a frame after the keys, says Searching… until the async source answers', async () => {
    const t = open();
    t.type('@');
    t.press('@e');
    t.press('@et');
    t.press('@eta');
    expect(t.searched).toEqual([]);
    await vi.advanceTimersByTimeAsync(20);
    // one search for the three keys of one frame
    expect(t.searched).toEqual(['eta']);
    expect(t.status()).toBe('Searching…');
    await vi.advanceTimersByTimeAsync(100);
    flush();
    expect(t.captions()).toEqual(['Functions4', 'Types2']);
    expect(t.status()).toBe('6 found');
  });

  it('aborts the search before when the query changes, and ignores what it would have answered', async () => {
    const t = open();
    t.type('@');
    t.press('@alpha');
    await vi.advanceTimersByTimeAsync(40);
    expect(t.searched).toEqual(['alpha']);
    t.press('@zeta');
    await vi.advanceTimersByTimeAsync(20);
    expect(t.aborted).toEqual(['alpha']);
    await vi.advanceTimersByTimeAsync(200);
    flush();
    expect(t.options().map((o) => o.textContent)).toEqual(['zetafn', 'zetatype']);
  });

  it('two sources opened for find (`findMode`): a caption each, eight rows a group, then Show all', async () => {
    const t = open({}, { findMode: true, initial: 'a' });
    expect(t.input().getAttribute('placeholder')).toBe('Find');
    await vi.advanceTimersByTimeAsync(120);
    flush();
    expect(t.captions()).toEqual(['Files9', 'Functions9', 'Types2']);
    const shown = (of: string) => t.options().filter((o) => o.getAttribute('data-answer')?.startsWith(`${of}:`));
    expect(shown('file')).toHaveLength(8);
    expect(shown('fn')).toHaveLength(8);
    const all = t.container.querySelector<HTMLElement>('[data-show-all="files:"]')!;
    expect(all.textContent).toBe('Show all 9');
    all.click();
    flush();
    expect(shown('file')).toHaveLength(9);
    expect(t.container.querySelector('[data-show-all="files:"]')).toBeNull();
    expect(t.container.querySelector('[data-show-all="symbols:fn"]')).not.toBeNull();
    // by the keys: the highlight on Show all, Enter shows the group whole and stays at its place
    const fnAll = t.options().findIndex((o) => o.getAttribute('data-show-all') === 'symbols:fn');
    const at = t.options().findIndex((o) => o.id === t.input().getAttribute('aria-activedescendant'));
    // the click left the highlight on the files' ninth row (Show all's place)
    expect(t.options()[at].getAttribute('data-answer')).toBe('file:kappa');
    for (let i = at; i < fnAll; i++) t.key('ArrowDown');
    t.key('Enter');
    expect(shown('fn')).toHaveLength(9);
    expect(t.input().getAttribute('aria-activedescendant')).toBe(t.options()[fnAll].id);
    expect(t.options()[fnAll].getAttribute('data-answer')).toBe('fn:kappa');
  });

  it('a pick (Enter, a click) goes to the app with its source, and closes the menu', () => {
    const t = open();
    t.type('/bet');
    t.key('Enter');
    expect(t.pick).toHaveBeenCalledWith(expect.objectContaining({ id: 'file:beta' }), t.files);
    expect(t.closed()).toBe(1);
    const u = open();
    u.type('/ta');
    // beta, delta, zeta, …
    u.options()[2].click();
    expect(u.pick).toHaveBeenLastCalledWith(expect.objectContaining({ id: 'file:zeta' }), u.files);
  });

  it('a row’s menu: its ⋯, a right-click, Shift+F10 on the highlighted row; none without `menu`', () => {
    const t = open();
    t.type('/eta');
    const [first, second] = t.options();
    first.querySelector<HTMLElement>('[data-find-more]')!.click();
    expect(t.menu).toHaveBeenLastCalledWith(
      expect.objectContaining({ id: 'file:beta' }),
      first.querySelector('[data-find-more]'),
      t.files,
    );
    expect(t.pick).not.toHaveBeenCalled();
    const e = new MouseEvent('contextmenu', { bubbles: true, cancelable: true });
    second.dispatchEvent(e);
    expect(e.defaultPrevented).toBe(true);
    expect(t.menu).toHaveBeenLastCalledWith(expect.objectContaining({ id: 'file:zeta' }), second, t.files);
    t.key('ArrowDown');
    t.key('F10', { shiftKey: true });
    expect(t.menu).toHaveBeenLastCalledWith(expect.objectContaining({ id: 'file:zeta' }), second, t.files);
    const u = open({ menu: undefined });
    u.type('/eta');
    expect(u.options()[0].querySelector('[data-find-more]')).toBeNull();
  });

  it('Escape clears the query, then is the menu’s; ⌫ on an empty box goes back to the commands', () => {
    const t = open({}, { findMode: 'files', initial: 'eta' });
    expect(t.captions()).toEqual(['Files4']);
    const e = t.key('Escape');
    expect(e.defaultPrevented).toBe(true);
    expect(t.input().value).toBe('');
    expect(t.options()).toHaveLength(0);
    expect(t.closed()).toBe(0);
    t.key('Escape');
    expect(t.closed()).toBe(1);
    const u = open();
    u.type('@');
    u.type('');
    expect(u.input().getAttribute('aria-label')).toBe('Command');
  });

  it('entered by a prefix, Escape clears the query and keeps the prefix (still in find); then it closes the menu', () => {
    const t = open();
    t.type('/eta');
    expect(t.options()).toHaveLength(4);
    const e = t.key('Escape');
    expect(e.defaultPrevented).toBe(true);
    expect(t.input().value).toBe('/');
    expect(t.input().getAttribute('aria-label')).toBe('Find');
    expect(t.options()).toHaveLength(0);
    expect(t.closed()).toBe(0);
    t.key('Escape');
    expect(t.closed()).toBe(1);
  });

  it('ARIA: the box a combobox naming the highlighted option of its listbox, captions not options, no axe violation', async () => {
    vi.useRealTimers();
    const t = open();
    t.type('/eta');
    const list = t.container.querySelector('[role=listbox]')!;
    expect(t.input().getAttribute('aria-controls')).toBe(list.id);
    expect(t.input().getAttribute('aria-activedescendant')).toBe(t.options()[0].id);
    expect(t.input().getAttribute('aria-describedby')).toBe(t.note()?.id);
    expect(t.container.querySelector('[data-caption]')?.getAttribute('role')).toBe('presentation');
    expect(await axeViolations(t.container)).toBe('');
  });

  it('the story: ⌘/Ctrl+P through the manager’s keymap opens find in every source', async () => {
    const mac = KeyPlatform.mac;
    KeyPlatform.mac = false;
    try {
      const host = document.createElement('div');
      document.body.append(host);
      render(() => <FindStage />, host);
      const stage = host.querySelector<HTMLElement>('[tabindex="0"]')!;
      const e = new KeyboardEvent('keydown', {
        key: 'p',
        code: 'KeyP',
        ctrlKey: true,
        bubbles: true,
        cancelable: true,
      });
      stage.dispatchEvent(e);
      await vi.advanceTimersByTimeAsync(0);
      flush();
      expect(e.defaultPrevented).toBe(true);
      const input = host.querySelector<HTMLInputElement>('input[role=combobox]')!;
      expect(input.getAttribute('aria-label')).toBe('Find');
      input.value = 'main';
      input.dispatchEvent(new Event('input', { bubbles: true }));
      await vi.advanceTimersByTimeAsync(300);
      flush();
      expect([...host.querySelectorAll('[data-caption]')].map((c) => c.textContent)).toEqual([
        'Files1',
        'Functions2',
        'Types1',
      ]);
    } finally {
      KeyPlatform.mac = mac;
    }
  });

  it('one source failing shows its error under its own caption; the others’ answers stay', async () => {
    const s = sources();
    const rejects: FindSource = {
      id: 'remote',
      title: 'Remote',
      search: () => Promise.reject(new Error('Remote is offline')),
    };
    const throws: FindSource = {
      id: 'index',
      title: 'Index',
      search: () => {
        throw new Error('Index is not built');
      },
    };
    const t = mount({
      manager: manager(),
      find: { sources: [s.files, rejects, throws], pick: vi.fn() },
      findMode: true,
      initial: 'eta',
    });
    await vi.advanceTimersByTimeAsync(0);
    flush();
    expect([...t.container.querySelectorAll('[data-caption]')].map((c) => c.textContent)).toEqual([
      'Files4',
      'Remote0',
      'Index0',
    ]);
    expect([...t.container.querySelectorAll('[data-find-error]')].map((c) => c.textContent)).toEqual([
      'Remote is offline',
      'Index is not built',
    ]);
    expect(t.options()).toHaveLength(4);
    expect(t.container.querySelector('[id$="-note"]')?.hasAttribute('data-error')).toBe(false);
  });

  it('Enter while this query’s search runs waits for it and picks its first answer, never the query before’s', async () => {
    const t = open();
    t.type('@');
    t.press('@alpha');
    await vi.advanceTimersByTimeAsync(150);
    flush();
    expect(t.options()[0].getAttribute('data-answer')).toBe('fn:alpha');
    t.press('@zeta');
    t.key('Enter');
    // the rows still show alpha's answers: nothing picked yet
    expect(t.pick).not.toHaveBeenCalled();
    expect(t.closed()).toBe(0);
    await vi.advanceTimersByTimeAsync(150);
    flush();
    expect(t.pick).toHaveBeenCalledTimes(1);
    expect(t.pick).toHaveBeenCalledWith(expect.objectContaining({ id: 'fn:zeta' }), t.symbols);
    expect(t.closed()).toBe(1);
  });

  it('a source rejecting with its own AbortError (the menu’s signal not aborted) is that source’s failure, not a stuck search', async () => {
    const s = sources();
    const timesOut: FindSource = {
      id: 'remote',
      title: 'Remote',
      search: () => Promise.reject(new DOMException('The request timed out', 'AbortError')),
    };
    const t = mount({
      manager: manager(),
      find: { sources: [s.files, timesOut], pick: vi.fn() },
      findMode: true,
      initial: 'eta',
    });
    await vi.advanceTimersByTimeAsync(0);
    flush();
    // said by the announcer (dom §7)
    flushAnnouncements();
    expect(
      announcerRegion('polite', t.container.querySelector('[aria-modal="true"]') ?? undefined)?.lastElementChild
        ?.textContent,
    ).toBe('4 found. Remote: The request timed out');
    expect(t.container.querySelector('[data-find-error]')?.textContent).toBe('The request timed out');
    expect(t.options()).toHaveLength(4);
  });

  it('refuses a find source whose prefix collides with a command menu prefix, naming both', () => {
    const s = sources();
    const scene = { char: '/', title: 'Scene', items: () => [] };
    expect(() =>
      mount({ manager: manager(), prefixes: [scene], find: { sources: [s.files, s.symbols], pick: vi.fn() } }),
    ).toThrow(/Find source "files": its prefix "\/" collides with the command menu's prefix "\/"/);
    const help: FindSource = { ...s.files, id: 'help', prefix: '??' };
    expect(() => mount({ manager: manager(), find: { sources: [help], pick: vi.fn() } })).toThrow(/prefix "\?"/);
    // apart: fine
    expect(() =>
      mount({ manager: manager(), prefixes: [{ ...scene, char: '#' }], find: { sources: [s.files], pick: vi.fn() } }),
    ).not.toThrow();
  });
});
