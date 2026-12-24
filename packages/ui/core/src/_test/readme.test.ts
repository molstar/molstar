/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { expect, it, vi } from 'vitest';
import { flush } from '../dom/index.js';
import { isMac } from '../keys/keys.js';
import { undoKey } from './readme-undo.js';

const text = (path: string) => readFileSync(new URL(path, import.meta.url), 'utf8');

it("the README's examples are the files that are type-checked and run here", () => {
  const shown = [...text('../../README.md').matchAll(/```tsx?\n([\s\S]*?)```/g)].map((m) => m[1]);
  const files = ['./readme-example.tsx', './readme-undo.ts'].map(text);
  expect(shown).toEqual(files.map((f) => f.slice(f.indexOf('import '))));
});

it("the README's first example: a page with its theme, ground, tips and a menu", async () => {
  document.body.innerHTML = '<div id="app"></div>';
  await import('./readme-example.js');
  const app = document.getElementById('app')!;
  expect(app.dataset.msuiTheme).toBe('auto');
  const button = app.querySelector('button')!;
  button.focus();
  button.dispatchEvent(new KeyboardEvent('keydown', { key: 'Tab', bubbles: true }));
  button.click();
  const rows = [...app.querySelectorAll<HTMLElement>('[role="menuitem"]')];
  expect(rows.map((r) => r.textContent)).toEqual(['Open', 'Remove']);
  rows[1].click();
  flush();
  expect(app.querySelector('p')!.textContent).toBe('Picked: Remove');
});

it("the README's key: Undo on its chord, not in a text field", () => {
  const history = { undo: vi.fn() };
  const input = document.createElement('input');
  document.body.replaceChildren(input);
  const on = undoKey(history);
  document.addEventListener('keydown', on);
  const press = (at: Element, key: string) =>
    at.dispatchEvent(
      new KeyboardEvent('keydown', { key, [isMac() ? 'metaKey' : 'ctrlKey']: true, bubbles: true, cancelable: true }),
    );
  expect([press(document.body, 'z'), press(document.body, 'y'), press(input, 'z')]).toEqual([false, true, true]);
  document.removeEventListener('keydown', on);
  expect(history.undo).toHaveBeenCalledTimes(1);
});
