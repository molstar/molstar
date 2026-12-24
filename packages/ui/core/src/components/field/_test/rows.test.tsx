/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// An app's own rows (field §1): the row's note, hidden and handle; a choice; facts.

import { afterEach, describe, expect, it } from 'vitest';
import { type Child, flush, render } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { ChoiceRow } from '../choice-row.js';
import { FactList, FactRow } from '../fact-row.js';
import { FormGroup, Row } from '../row.js';

afterEach(() => {
  document.body.innerHTML = '';
});

function mount(view: () => Child) {
  const container = document.createElement('div');
  document.body.append(container);
  render(view, container);
  flush();
  return container;
}

describe('Row', () => {
  it('a note may come, change and go: it describes the control, and there is no line while it is empty', () => {
    const note = state<string | undefined>(undefined);
    const hidden = state(false);
    const el = mount(() => (
      <FormGroup>
        <Row head="Name" note={note} hidden={hidden} data={{ row: 'name' }}>
          <input />
        </Row>
      </FormGroup>
    ));
    const row = el.querySelector<HTMLElement>('[data-row=name]')!;
    const line = document.getElementById(row.querySelector('input')!.getAttribute('aria-describedby')!)!;
    expect([line.hidden, line.textContent]).toEqual([true, '']);
    note.set('Taken');
    flush();
    expect([line.hidden, line.textContent]).toEqual([false, 'Taken']);
    note.set(undefined);
    hidden.set(true);
    flush();
    expect([line.hidden, row.hidden]).toEqual([true, true]);
  });
});

describe('ChoiceRow', () => {
  it('is a labelled select: a pick is told, an option that is out says why', () => {
    const value = state<string | undefined>('b');
    const el = mount(() => (
      <ChoiceRow
        label="Method"
        options={[
          ['a', 'Align'],
          ['b', 'Fit'],
          ['c', 'Match'],
        ]}
        value={value}
        onChange={(v) => value.set(v)}
        unavailable={{ c: 'Needs two' }}
      />
    ));
    const button = el.querySelector<HTMLButtonElement>('button[aria-label^=Method]')!;
    expect(button.textContent).toContain('Fit');
    button.click();
    flush();
    const options = [...document.querySelectorAll<HTMLElement>('[role=option]')];
    expect(options[2].textContent).toContain('Needs two');
    options[0].click();
    flush();
    expect(value.value).toBe('a');
    expect(button.textContent).toContain('Align');
  });
});

describe('FactList', () => {
  it('a description list: each value with its name, a value that follows its state', () => {
    const atoms = state('1,234');
    const el = mount(() => (
      <FactList data={{ facts: '' }}>
        <FactRow label="Atoms" value={atoms} />
        <FactRow label="Chains" value="2" />
      </FactList>
    ));
    const list = el.querySelector('dl[data-facts]')!;
    const read = () => [...list.children].map((r) => [...r.children].map((c) => `${c.localName}:${c.textContent}`));
    expect(read()).toEqual([
      ['dt:Atoms', 'dd:1,234'],
      ['dt:Chains', 'dd:2'],
    ]);
    atoms.set('5');
    flush();
    expect(read()[0][1]).toBe('dd:5');
  });
});
