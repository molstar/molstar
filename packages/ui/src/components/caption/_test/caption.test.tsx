/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { Caption } from '../caption.js';

afterEach(() => {
  document.body.innerHTML = '';
});

describe('Caption', () => {
  it('names the control and follows its value; the label carries the id that names the strip', () => {
    const container = document.createElement('div');
    document.body.append(container);
    const value = new State('Cartoon');
    render(() => <Caption label="Type" value={value} id="type-caption" />, container);
    flush();
    const [label, shown] = [...container.firstElementChild!.children] as HTMLElement[];
    expect(label.id).toBe('type-caption');
    expect(label.textContent).toBe('Type');
    expect(shown.textContent).toBe('Cartoon');
    value.set('Spacefill');
    flush();
    expect(shown.textContent).toBe('Spacefill');
  });

  it('is one line at any width: the name keeps its width, the value fades where cut, whole in its tooltip (styles §5)', () => {
    // jsdom lays nothing out: the rules the Inspector pattern measured at 180 px are held here as text.
    const css = readFileSync(path.resolve(import.meta.dirname, '../_generated/caption.module.css.ts'), 'utf8');
    const rule = (selector: string) => {
      const at = css.indexOf(`${selector} {`);
      return at < 0 ? '' : css.slice(at, css.indexOf('\n}', at));
    };
    const caption = rule('.msui-caption-caption');
    expect(caption).toContain('display: flex');
    expect(caption).not.toContain('wrap');
    expect(rule('.msui-caption-label')).toMatch(/flex: none/);
    const shown = rule('.msui-caption-value');
    for (const decl of [
      'min-width: 0',
      'white-space: nowrap',
      'overflow: hidden',
      'animation-name: msui-fade-overflow',
    ])
      expect(shown).toContain(decl);
    expect(shown).toContain('var(--msui-fade)');

    const container = document.createElement('div');
    document.body.append(container);
    render(() => <Caption label="Color" value="Secondary structure" />, container);
    flush();
    expect((container.firstElementChild!.children[1] as HTMLElement).hasAttribute('data-tip-overflow')).toBe(true);
  });
});
