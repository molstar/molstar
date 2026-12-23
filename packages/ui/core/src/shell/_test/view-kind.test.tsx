/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it } from 'vitest';
import { domView, flush, render } from '../../dom/index.js';
import { ShellModel, type ShellViewDef } from '../shell-model.js';
import { ViewFrame } from '../view-frame.js';
import { standardParts } from '../standard-parts.js';

afterEach(() => {
  document.body.innerHTML = '';
});

function mount(def: ShellViewDef) {
  const shell = new ShellModel({ parts: standardParts() });
  shell.registerViews([def]);
  const container = document.createElement('div');
  document.body.append(container);
  const dispose = render(() => <ViewFrame shell={shell} ref={def.id} def={def} placement="docked" />, container);
  flush();
  return { container, dispose, header: container.querySelector('header')! };
}

describe('ViewFrame: the kind word', () => {
  it('follows the title, before the actions, and follows its state', () => {
    const kind = new State('Drawing');
    const m = mount({
      id: 'inspector',
      title: 'Body',
      icon: 'layers',
      kind,
      actions: domView(() => <button type="button">Hide</button>),
      render: domView(() => <p>body</p>),
    });
    // the title and the kind one line (styles §10), what is after it in the header next
    const line = m.header.querySelector('h2')!.parentElement!;
    const header = [...m.header.children];
    const parts = [...line.children, ...header.slice(header.indexOf(line) + 1)];
    const title = parts.findIndex((el) => el.tagName === 'H2');
    expect(parts[title + 1].textContent).toBe('Drawing');
    expect(parts[title + 2].textContent).toBe('Hide');
    kind.set('Component');
    flush();
    expect(parts[title + 1].textContent).toBe('Component');
    m.dispose();
  });

  it('is not there without one', () => {
    const m = mount({ id: 'layers', title: 'Layers', icon: 'layers', render: domView(() => <p>body</p>) });
    expect(m.header.textContent).toBe('Layers');
    m.dispose();
  });
});
