/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { render } from '../../../dom/index.js';
import { ViewNote } from '../blocks.js';

const off: (() => void)[] = [];
afterEach(() => {
  for (const f of off.splice(0)) f();
  document.body.replaceChildren();
});

describe('ViewNote (styles §8.4)', () => {
  it('says what stands in the way as a status, its way out beside it', () => {
    const clear = vi.fn();
    off.push(
      render(
        () => <ViewNote action={<button onClick={clear}>Clear</button>}>A part's color lies over it</ViewNote>,
        document.body,
      ),
    );
    const note = document.querySelector<HTMLElement>('[role="status"]')!;
    expect(note.firstElementChild!.textContent).toBe("A part's color lies over it");
    note.querySelector('button')!.click();
    expect(clear).toHaveBeenCalledOnce();
  });
});
