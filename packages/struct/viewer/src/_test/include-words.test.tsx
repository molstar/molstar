/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Snapshots' and Export's Include (multi-selects, ui's params §3): the checklist's words are the form's own (All,
// None, Search), never built from the row's label ("All include", "Search include").

import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { render } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { SessionParams } from '../views/export/export-files-model.js';
import { includeParams } from '../views/snapshots/snapshots-view.js';

// waited on what it needs (the field drawn, the checklist open), never a fixed time: a busy machine is slower than 20 ms
const until = <T,>(get: () => T | null | undefined) =>
  vi.waitFor(
    () => {
      const v = get();
      if (!v) throw new Error('not yet');
      return v;
    },
    { timeout: 10_000, interval: 5 },
  );
afterEach(() => {
  document.body.innerHTML = '';
});

describe('Include’s words (params §3)', () => {
  for (const [name, params] of [
    ['Snapshots', includeParams],
    ['Export', { include: SessionParams.include }],
  ] as const) {
    it(`${name}: every level chosen reads All; the checklist says All, None and Search, never “… include”`, async () => {
      const form = new ParamsFormModel(params as typeof includeParams);
      const options = (params.include as { options: readonly (readonly [string, string])[] }).options;
      form.set('include', options.map(([o]) => o) as never);
      const container = document.createElement('div');
      document.body.append(container);
      render(() => <ParamsForm form={form} />, container);
      const field = await until(() => container.querySelector<HTMLButtonElement>('[aria-haspopup=dialog]'));
      expect(field.textContent).toBe('All');
      field.click();
      const dialog = await until(() =>
        document.querySelector('[role=dialog]')?.querySelector('button:not([role=option])')
          ? document.querySelector('[role=dialog]')
          : null,
      );
      const words = [...dialog.querySelectorAll('button:not([role=option])')].map((b) => b.textContent);
      expect(words).toEqual(['All', 'None']);
      // the row's label is beside the field; nothing in the checklist is built from it
      expect(dialog.textContent).not.toMatch(/include/i);
      for (const el of dialog.querySelectorAll('button:not([role=option]), input'))
        expect(el.getAttribute('aria-label') ?? '').not.toMatch(/include/i);
      const search = dialog.querySelector('input');
      if (options.length > 5) expect(search?.getAttribute('aria-label')).toBe('Search');
    });
  }
});
