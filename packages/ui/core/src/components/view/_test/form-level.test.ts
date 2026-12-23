// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import path from 'node:path';
import { afterEach, describe, expect, it } from 'vitest';
import { applyGeneratedSheet } from '../../../testing/sheet.js';

const sheet = (file: string) => path.resolve(import.meta.dirname, '../..', file);
const Sheets = ['view/row', 'expandable/expandable', 'field/field'].map((f) =>
  sheet(f.replace(/\/(.*)$/, '/_generated/$1.module.css.ts')),
);

const form = '<div class="msui-field-form" data-form></div>';
const fold = (inner: string) =>
  `<section class="msui-expandable-expandable" data-variant="concise" data-open=""><div class="msui-expandable-body" role="region">${inner}</div></section>`;
const options = (inner: string) => `<div class="msui-view-row-rowOptions">${inner}</div>`;

describe('a form’s level is its host’s, whichever sheet loads first (styles §9)', () => {
  const off: (() => void)[] = [];
  afterEach(() => {
    for (const f of off.splice(0)) f();
    document.body.replaceChildren();
  });

  it.each([
    ['the hosts first', Sheets],
    ['the form first', [...Sheets].reverse()],
  ])('%s', (_, sheets) => {
    off.push(...sheets.map(applyGeneratedSheet));
    const level = (html: string) => {
      document.body.innerHTML = html;
      return getComputedStyle(document.querySelector('[data-form]')!).getPropertyValue('--msui-form-level').trim();
    };
    const wrapped = `<div>${form}</div>`;
    expect(level(form)).toBe('0');
    for (const f of [form, wrapped]) {
      expect(level(options(f))).toBe('1');
      expect(level(fold(f))).toBe('1');
      expect(level(options(fold(f)))).toBe('2');
    }
  });
});
