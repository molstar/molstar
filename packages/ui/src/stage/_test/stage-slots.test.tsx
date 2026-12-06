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
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { type Child, flush, render } from '../../dom/index.js';
import { Stage, type StageInsets, type StageProps } from '../stage.js';
import { StageModel } from '../stage-model.js';

const css = readFileSync(path.resolve(import.meta.dirname, '../_generated/stage.module.css.ts'), 'utf8');

// The stage's slots (stage §2): every slot keeps to the four-edge insets (the content's rectangle), each slot one line
// that yields by cutting. jsdom lays nothing out: the boxes are the custom properties the stage writes and the rules its
// generated CSS holds.

/** A top-level rule's body in the generated CSS (its first occurrence). */
function rule(selector: string): string {
  const at = css.indexOf(`\n${selector} {`);
  expect(at, selector).toBeGreaterThanOrEqual(0);
  return css.slice(at, css.indexOf('\n}', at));
}

beforeEach(() => {
  vi.stubGlobal('matchMedia', () => ({ matches: false }));
});

let disposers: (() => void)[] = [];
afterEach(() => {
  for (const d of disposers) d();
  disposers = [];
  document.body.innerHTML = '';
});

function mount(props: Partial<StageProps> & { canvas?: Child } = {}) {
  const model = props.model ?? new StageModel({ empty: false });
  const container = document.createElement('div');
  document.body.append(container);
  disposers.push(render(() => <Stage model={model} canvas={<div />} {...props} />, container));
  disposers.push(() => model.dispose());
  return { root: container.querySelector<HTMLElement>('[data-msui-stage]')!, model };
}

const prop = (el: HTMLElement, name: string) => el.style.getPropertyValue(name);

describe('the insets on four edges', () => {
  it('writes each edge and each bottom corner, following a state', () => {
    const insets = new State<StageInsets>({ top: 40, right: 30, bottom: 20, left: 10, bottomLeft: 5, bottomRight: 6 });
    const { root } = mount({ insets });
    expect(prop(root, '--msui-stage-inset-top')).toBe('40px');
    expect(prop(root, '--msui-stage-inset-right')).toBe('30px');
    expect(prop(root, '--msui-stage-inset-bottom')).toBe('20px');
    expect(prop(root, '--msui-stage-inset-left')).toBe('10px');
    expect(prop(root, '--msui-stage-cover-left')).toBe('5px');
    expect(prop(root, '--msui-stage-cover-right')).toBe('6px');
    insets.set({ left: 220 });
    flush();
    expect(prop(root, '--msui-stage-inset-left')).toBe('220px');
    expect(prop(root, '--msui-stage-inset-top')).toBe('0px');
    expect(prop(root, '--msui-stage-cover-left')).toBe('0px');
  });

  it("a pane's bottom-corner insets alone (shell §2.1) cover only the bottom row's ends", () => {
    const { root } = mount({ insets: { bottomLeft: 120, bottomRight: 96 } });
    expect(prop(root, '--msui-stage-cover-left')).toBe('120px');
    expect(prop(root, '--msui-stage-cover-right')).toBe('96px');
    for (const edge of ['top', 'right', 'bottom', 'left']) expect(prop(root, `--msui-stage-inset-${edge}`)).toBe('0px');
  });

  it('every slot keeps to them: the band, the lead, the top-right column, the bottom row, the overlays', () => {
    const top = rule('.msui-stage-top');
    expect(top).toMatch(/top: var\(--msui-stage-inset-top\)/);
    expect(top).toMatch(/right: var\(--msui-stage-inset-right\)/);
    expect(top).toMatch(/left: var\(--msui-stage-inset-left\)/);
    // under the band: from the top inset and the band's height
    expect(rule('.msui-stage-stage')).toMatch(
      /--msui-stage-above: calc\(var\(--msui-stage-inset-top\) \+ var\(--msui-stage-top-inset\)/,
    );
    const lead = rule('.msui-stage-lead');
    expect(lead).toMatch(/top: calc\(var\(--msui-stage-above\) \+ var\(--msui-stage-edge\)\)/);
    expect(lead).toMatch(/left: calc\(var\(--msui-stage-edge\) \+ var\(--msui-stage-inset-left\)\)/);
    const topRight = rule('.msui-stage-topRight');
    expect(topRight).toMatch(/top: calc\(var\(--msui-stage-above\) \+ var\(--msui-stage-edge\)\)/);
    expect(topRight).toMatch(/right: calc\(var\(--msui-stage-edge\) \+ var\(--msui-stage-inset-right\)\)/);
    const bottom = rule('.msui-stage-bottom');
    expect(bottom).toMatch(/bottom: calc\(var\(--msui-stage-edge\) \+ var\(--msui-stage-inset-bottom\)\)/);
    expect(bottom).toMatch(/left: calc\([^;]*--msui-stage-inset-left[^;]*--msui-stage-cover-left/);
    expect(bottom).toMatch(/right: calc\([^;]*--msui-stage-inset-right[^;]*--msui-stage-cover-right/);
    expect(rule('.msui-stage-overlays')).toMatch(
      /inset: var\(--msui-stage-inset-top\) var\(--msui-stage-inset-right\) var\(--msui-stage-inset-bottom\)\s+var\(--msui-stage-inset-left\)/,
    );
  });
});
