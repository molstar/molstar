/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Arpit Agarwal <79632012+Aarpit688@users.noreply.github.com>
 */

// @vitest-environment jsdom

import { createElement, useLayoutEffect } from 'react';
import { flushSync } from 'react-dom';
import { createRoot } from 'react-dom/client';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { DefaultPluginUISpec } from '../default-spec.js';
import { createPluginUI } from '../index.js';
import { renderReact18 } from '../react18.js';

afterEach(() => {
  document.body.innerHTML = '';
});

async function create(cleanup = vi.fn()) {
  const host = document.createElement('div');
  document.body.appendChild(host);

  function Wrapper(props: { children?: any }) {
    useLayoutEffect(() => cleanup, []);
    return props.children;
  }

  const plugin = await createPluginUI({
    target: host,
    spec: DefaultPluginUISpec(),
    render: (element, target) => renderReact18(createElement(Wrapper, null, element), target),
  });
  return { host, plugin, cleanup };
}

describe('PluginUIContext.dispose', () => {
  it('unmounts the UI created by createPluginUI once', async () => {
    const { host, plugin, cleanup } = await create();
    expect(host.childElementCount).toBe(1);

    plugin.dispose();
    await vi.waitFor(() => expect(host.childElementCount).toBe(0));
    expect(cleanup).toHaveBeenCalledTimes(1);

    plugin.dispose();
    await Promise.resolve();
    expect(cleanup).toHaveBeenCalledTimes(1);
  });

  it('can be called while a parent React component unmounts', async () => {
    const error = vi.spyOn(console, 'error').mockImplementation(() => {});
    const { host, plugin, cleanup } = await create();
    error.mockClear();

    function Parent() {
      useLayoutEffect(() => () => plugin.dispose(), []);
      return null;
    }
    const parent = createRoot(document.createElement('div'));
    flushSync(() => parent.render(createElement(Parent)));
    parent.unmount();

    await vi.waitFor(() => expect(host.childElementCount).toBe(0));
    expect(cleanup).toHaveBeenCalledTimes(1);
    // React reports a root unmounted synchronously while another one renders or unmounts
    const messages = error.mock.calls.map((args) => String(args[0]));
    expect(messages.filter((m) => m.includes('synchronously unmount'))).toEqual([]);
    error.mockRestore();
  });
});
