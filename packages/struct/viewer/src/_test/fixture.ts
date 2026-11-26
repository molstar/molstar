/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the viewer's tests share: a default plugin (made once per file), a host element, 1CBS loaded from the
// repository's examples as data (jsdom's `File` is not one the engine reads), a key as a browser sends it.

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { flush } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { createStructViewer, type StructViewer, type StructViewerOptions, type StructViewerSpec } from '../index.js';

export const defaultPlugin = () => testStructPlugin({ features: DefaultStructPluginSpec().features, replace: true });

let cif: string | undefined;

/** 1CBS into the plugin, as the host's load. */
export async function load1cbs(plugin: StructPlugin): Promise<void> {
  cif ??= readFileSync(resolve(import.meta.dirname, '../../../../../data/examples/1cbs_updated.cif'), 'utf8');
  const r = await plugin.api.data.loadData({ data: cif, format: 'mmcif' }, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  await plugin.settle();
}

/** A viewer in a fresh host element; `close` disposes it and removes the element. */
export async function mountViewer(
  plugin: StructPlugin,
  spec?: StructViewerSpec,
  options?: StructViewerOptions,
): Promise<{ viewer: StructViewer; el: HTMLElement; close(): Promise<void> }> {
  const el = document.createElement('div');
  document.body.append(el);
  const viewer = await createStructViewer(plugin, el, spec, options);
  flush();
  return {
    viewer,
    el,
    async close() {
      await viewer.dispose();
      el.remove();
    },
  };
}

export function key(target: EventTarget, k: string, init: KeyboardEventInit = {}): KeyboardEvent {
  const e = new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true, composed: true, ...init });
  target.dispatchEvent(e);
  flush();
  return e;
}

export const microtasks = async (n = 4) => {
  for (let i = 0; i < n; i++) await Promise.resolve();
  flush();
};
