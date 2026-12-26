/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { GoneModuleError, PerhapsGoneModuleError } from '@molstar/core/util/load-module';
import { setPageReload } from '../page-reload.js';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { LoadOnce } from '../../../load-once.js';
import { type ContentState, contentLine } from '../content-state.js';
import { LazyPart } from '../lazy-part.js';
import { ViewContent } from '../view-content.js';

let dispose: (() => void) | undefined;
afterEach(() => {
  dispose?.();
  dispose = undefined;
  document.body.innerHTML = '';
});
const host = (content: () => any) => {
  const el = document.createElement('div');
  document.body.append(el);
  dispose = render(content, el);
  return el;
};
const settle = async () => {
  for (let i = 0; i < 8; i++) await Promise.resolve();
  flush();
};
const button = (el: Element, words: string) => [...el.querySelectorAll('button')].find((b) => b.textContent === words);

describe('a content state (styles §8.6)', () => {
  it('is one line in a row and its look in a view, in the same words', () => {
    const run = vi.fn();
    const act = { label: 'Do it', run };
    const cases: [ContentState<number>, string | undefined, string, string | undefined][] = [
      [{ state: 'off', offer: 'Computed here.', action: act }, 'Off', 'Computed here.', 'Do it'],
      [{ state: 'off' }, 'Off', 'Off', undefined],
      [{ state: 'loading' }, 'Loading…', 'Loading…', undefined],
      [{ state: 'loading', what: 'Fetching…', cancel: act }, 'Fetching…', 'Fetching…', 'Do it'],
      [{ state: 'empty', why: 'No waters', action: act }, 'No waters', 'No waters', 'Do it'],
      [{ state: 'unavailable', why: 'no cell' }, 'Not available: no cell', 'no cell', undefined],
      [{ state: 'failed', message: 'offline', retry: act }, 'Failed: offline', 'offline', 'Do it'],
      [{ state: 'ready', value: 0 }, undefined, 'value 0', undefined],
    ];
    const state = new State<ContentState<number>>(cases[0][0]);
    const el = host(() => <ViewContent state={state}>{(v) => <p>value {v}</p>}</ViewContent>);
    for (const [now, line, said, action] of cases) {
      state.set(now);
      flush();
      expect(contentLine(now)).toBe(line);
      expect(el.textContent).toContain(said);
      expect([...el.querySelectorAll('button')].map((b) => b.textContent)).toEqual(action ? [action] : []);
      expect(el.querySelector('[data-content]')!.getAttribute('aria-busy')).toBe(
        now.state === 'loading' ? 'true' : null,
      );
    }
  });

  it('ready, its content is made once and follows the value; away and back, it is made again', () => {
    const made = vi.fn();
    const state = new State<ContentState<string>>({ state: 'ready', value: 'a' });
    const el = host(() => (
      <ViewContent state={state}>
        {(v) => {
          made();
          return <p>{v}</p>;
        }}
      </ViewContent>
    ));
    state.set({ state: 'ready', value: 'b' });
    flush();
    expect([el.textContent, made.mock.calls.length]).toEqual(['b', 1]);
    state.set({ state: 'loading' });
    flush();
    state.set({ state: 'ready', value: 'c' });
    flush();
    expect([el.textContent, made.mock.calls.length]).toEqual(['c', 2]);
  });
});

describe('a lazy part (styles §8.6)', () => {
  it('that could not load says so; its Retry works in place, its focus kept, then passed to what loaded', async () => {
    const error = vi.spyOn(console, 'error').mockImplementation(() => {});
    let end!: { ok(v: { word: string }): void; no(e: Error): void };
    const from = vi.fn(() => new Promise<{ word: string }>((ok, no) => (end = { ok, no })));
    const code = new LoadOnce(from);
    const el = host(() => (
      <>
        <LazyPart code={code} what="The plot">
          {(m) => <button type="button">{m.word}</button>}
        </LazyPart>
        <section>
          <LazyPart code={code} what="The plot">
            {(m) => <i>{m.word}</i>}
          </LazyPart>
        </section>
      </>
    ));
    expect(el.textContent).toContain('Loading…');
    end.no(new Error('offline'));
    await settle();
    expect(error).toHaveBeenCalled();
    expect(el.textContent).toBe('The plot could not loadRetryThe plot could not loadRetry');
    const retry = button(el, 'Retry')!;
    retry.focus();
    retry.click();
    await settle();
    // the same line, at work: nothing jumps
    expect([retry.isConnected, retry.getAttribute('aria-busy'), document.activeElement === retry]).toEqual([
      true,
      'true',
      true,
    ]);
    retry.click();
    expect(from).toHaveBeenCalledTimes(2);
    end.ok({ word: 'drawn' });
    await settle();
    // every part of the one code follows
    expect(el.textContent).toBe('drawndrawn');
    expect(document.activeElement).toBe(button(el, 'drawn'));
  });

  it('there already, shows at once; mounted again after a failure, it is asked for again', async () => {
    vi.spyOn(console, 'error').mockImplementation(() => {});
    let fail = true;
    const code = new LoadOnce(() => {
      if (fail) throw new Error('offline');
      return Promise.resolve('here');
    });
    const part = () => (
      <LazyPart code={code} what="It">
        {(m) => <b>{m}</b>}
      </LazyPart>
    );
    host(part);
    await settle();
    expect(code.state.value).toBe('failed');
    dispose!();
    fail = false;
    const again = host(part);
    await settle();
    expect(again.textContent).toBe('here');
    dispose!();
    expect(host(part).textContent).toBe('here');
  });

  it('gone since the page was opened: the Reload of the page, where it gave one; perhaps gone: Retry first', async () => {
    vi.spyOn(console, 'error').mockImplementation(() => {});
    const said = async (e: Error) => {
      const code = new LoadOnce<string>(() => Promise.reject(e));
      const el = host(() => (
        <LazyPart code={code} what="The plot">
          {(m) => <b>{m}</b>}
        </LazyPart>
      ));
      await settle();
      return el;
    };
    const gone = new GoneModuleError(new Error('404'));
    const perhaps = new PerhapsGoneModuleError(new Error('403'));
    // a part in another's page: it only says it
    expect((await said(gone)).textContent).toBe('The plot could not load: the page was updated since it was opened');
    expect((await said(perhaps)).textContent).toBe('The plot could not loadRetry');
    const reload = vi.fn();
    const release = setPageReload(reload);
    const el = await said(gone);
    expect(el.textContent).toBe('The plot could not load: the page was updated since it was openedReload');
    el.querySelector('button')!.click();
    await vi.waitFor(() => expect(reload).toHaveBeenCalledTimes(1));
    expect((await said(perhaps)).textContent).toBe('The plot could not loadRetryReload');
    release();
    expect((await said(perhaps)).textContent).toBe('The plot could not loadRetry');
  });
});
