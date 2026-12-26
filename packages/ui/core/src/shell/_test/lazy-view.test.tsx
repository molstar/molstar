/** @jsxImportSource @molstar/ui/dom */
// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { domView, ViewScope } from '../../dom/index.js';
import { ShellModel, type ShellViewContext } from '../shell-model.js';
import { lazyView, viewContext } from '../view-frame.js';
import { standardParts } from '../standard-parts.js';

// A lazy view (shell §2, Lazy views): loaded on its first show; a failed load is one line with a Retry.

const body = domView<ShellViewContext>(() => <p data-testid="loaded">Loaded</p>);
const ctxOf = () => viewContext(new ShellModel({ parts: standardParts() }), 'plot', 'docked');
const settle = async () => {
  for (let i = 0; i < 5; i++) await Promise.resolve();
};

describe('lazyView', () => {
  it('loads on its first show, once, however many times it is shown', async () => {
    const load = vi.fn(async () => body);
    const view = lazyView(load, { what: 'The plot' });
    expect(load).not.toHaveBeenCalled();
    const ctx = ctxOf();
    const a = document.createElement('div');
    const stopA = view.mount(a, ctx, new ViewScope());
    await settle();
    expect(a.textContent).toBe('Loaded');
    stopA();
    const b = document.createElement('div');
    view.mount(b, ctx, new ViewScope());
    await settle();
    expect(b.textContent).toBe('Loaded');
    expect(load).toHaveBeenCalledTimes(1);
  });

  it('draws one line with a Retry when the load fails, and loads when Retry is pressed', async () => {
    let fail = true;
    const load = vi.fn(async () => {
      if (fail) throw new Error('offline');
      return body;
    });
    const view = lazyView(load, { what: 'The plot' });
    const host = document.createElement('div');
    document.body.append(host);
    view.mount(host, ctxOf(), new ViewScope());
    await settle();
    expect(host.textContent).toContain('The plot could not load');
    const retry = [...host.querySelectorAll('button')].find((b) => b.textContent === 'Retry')!;
    expect(host.querySelectorAll('[role="status"]')).toHaveLength(1);
    fail = false;
    retry.click();
    await settle();
    expect(host.textContent).toBe('Loaded');
    expect(load).toHaveBeenCalledTimes(2);
    host.remove();
  });

  it('says it in the app words, and draws nothing after it is disposed', async () => {
    const load = vi.fn(async () => body);
    const view = lazyView(load, {
      what: 'Plot',
      labels: { loadFailed: (w) => `${w}: failed`, retry: 'Again' },
    });
    const host = document.createElement('div');
    const stop = view.mount(host, ctxOf(), new ViewScope());
    stop();
    await settle();
    expect(host.textContent).toBe('');
    const bad = lazyView(
      async () => {
        throw new Error('x');
      },
      { what: 'Plot', labels: { loadFailed: (w) => `${w}: failed`, retry: 'Again' } },
    );
    const h2 = document.createElement('div');
    bad.mount(h2, ctxOf(), new ViewScope());
    await settle();
    expect(h2.textContent).toBe('Plot: failedAgain');
  });

  it('mounted by a host without a shell, loads, and fails in the words by default', async () => {
    let fail = true;
    const view = lazyView(
      async () => {
        if (fail) throw new Error('offline');
        return body;
      },
      { what: 'The plot' },
    );
    const host = document.createElement('div');
    view.mount(host, {} as ShellViewContext, new ViewScope());
    await settle();
    expect(host.textContent).toBe('The plot could not loadRetry');
    fail = false;
    host.querySelector('button')!.click();
    await settle();
    expect(host.textContent).toBe('Loaded');
  });

  it('draws the line when the loaded renderer throws as it mounts', async () => {
    const broken = {
      mount: () => {
        throw new Error('bad renderer');
      },
    };
    const view = lazyView(async () => broken, { what: 'The plot' });
    const host = document.createElement('div');
    view.mount(host, ctxOf(), new ViewScope());
    await settle();
    expect(host.textContent).toContain('The plot could not load');
  });
});
