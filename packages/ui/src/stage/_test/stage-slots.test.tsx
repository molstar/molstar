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
import { SlotsDemo, SlotText } from '../_stories/slots.js';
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
    expect(top).toMatch(/top: calc\(var\(--msui-stage-inset-top\) \+ var\(--msui-stage-toolbar-room\)\)/);
    expect(top).toMatch(/right: var\(--msui-stage-inset-right\)/);
    expect(top).toMatch(/left: var\(--msui-stage-inset-left\)/);
    // under the band: from the top inset, the toolbar line's room and the band's height
    expect(rule('.msui-stage-stage')).toMatch(
      /--msui-stage-above: calc\(var\(--msui-stage-inset-top\) \+ var\(--msui-stage-toolbar-room\) \+ var\(--msui-stage-top-inset\)/,
    );
    // the lead's line (the lead and the top-right column) inside the four insets
    const upper = rule('.msui-stage-upper');
    expect(upper).toMatch(/top: calc\(var\(--msui-stage-above\) \+ var\(--msui-stage-edge\)\)/);
    expect(upper).toMatch(/left: calc\(var\(--msui-stage-edge\) \+ var\(--msui-stage-inset-left\)\)/);
    expect(upper).toMatch(/right: calc\(var\(--msui-stage-edge\) \+ var\(--msui-stage-inset-right\)\)/);
    expect(upper).toMatch(/bottom: calc\(var\(--msui-stage-edge\) \+ var\(--msui-stage-inset-bottom\)\)/);
    const bottom = rule('.msui-stage-bottom');
    expect(bottom).toMatch(/bottom: calc\(var\(--msui-stage-edge\) \+ var\(--msui-stage-inset-bottom\)\)/);
    expect(bottom).toMatch(/left: calc\([^;]*--msui-stage-inset-left[^;]*--msui-stage-cover-left/);
    expect(bottom).toMatch(/right: calc\([^;]*--msui-stage-inset-right[^;]*--msui-stage-cover-right/);
    expect(rule('.msui-stage-overlays')).toMatch(
      /inset: var\(--msui-stage-inset-top\) var\(--msui-stage-inset-right\) var\(--msui-stage-inset-bottom\)\s+var\(--msui-stage-inset-left\)/,
    );
  });
});

describe('the slots one line each', () => {
  const narrow = () => {
    const model = new StageModel({ empty: false });
    model.showInRow('a', true);
    model.showInRow('b', true);
    const view = mount({
      model,
      toolbar: <span data-item="toolbar">line</span>,
      top: <span data-item="top">band</span>,
      lead: [<span data-item="lead">lead one</span>, <span data-item="lead2">lead two</span>],
      topRight: <span data-item="top-right">legend</span>,
      status: <span data-item="status">a long message</span>,
      row: { a: () => <span data-item="a">first</span>, b: () => <span data-item="b">second</span> },
      corner: <span data-item="corner">tools</span>,
      overlays: <span data-item="overlay">chip</span>,
    });
    model.setSize(360, 300);
    flush();
    return view;
  };
  const slotOf = (root: HTMLElement, item: string) => root.querySelector(`[data-item="${item}"]`)!.parentElement!;
  const line = (el: Element) => el.classList.contains('msui-stage-line');

  it('at a narrow width each slot is one line that cuts: the toolbar, the status, the row slots; the lead stacks', () => {
    const { root } = narrow();
    expect(root.hasAttribute('data-compact')).toBe(true);
    for (const item of ['toolbar', 'status', 'a']) expect(line(slotOf(root, item)), item).toBe(true);
    // the lead stacks its items (a column, as an app's deck over its bar), each one line cut on its own
    expect(line(slotOf(root, 'lead'))).toBe(false);
    expect(slotOf(root, 'lead2')).toBe(slotOf(root, 'lead'));
    const lead = rule('.msui-stage-lead');
    expect(lead).toMatch(/display: grid/);
    expect(lead).toMatch(/grid-template-columns: minmax\(0, auto\)/);
    const leadItem = /:where\(\.msui-stage-lead\) > \* \{([^}]*)\}/.exec(css)?.[1] ?? '';
    expect(leadItem).toMatch(/white-space: nowrap/);
    expect(leadItem).toMatch(/text-overflow: ellipsis/);
    expect(leadItem).toMatch(/max-width: 100%/);
    // the row's two slots on their one line
    expect(slotOf(root, 'b')).toBe(slotOf(root, 'a'));
    // the corner and the top-right column never cut
    for (const item of ['corner', 'top-right']) expect(line(slotOf(root, item)), item).toBe(false);
    // the lead shares its line with the top-right column
    expect(slotOf(root, 'lead').parentElement).toBe(slotOf(root, 'top-right').parentElement);
  });

  it('a line never wraps: its items clip with an ellipsis, the first yielding first; the corner never yields', () => {
    const lineRule = /:where\(\.msui-stage-line\) \{([^}]*)\}/.exec(css)?.[1] ?? '';
    expect(lineRule).toMatch(/flex-wrap: nowrap/);
    expect(lineRule).toMatch(/overflow: clip/);
    expect(lineRule).toMatch(/white-space: nowrap/);
    const item = /:where\(\.msui-stage-line\) > \* \{([^}]*)\}/.exec(css)?.[1] ?? '';
    expect(item).toMatch(/min-width: 0/);
    expect(item).toMatch(/text-overflow: ellipsis/);
    expect(css).toMatch(/:where\(\.msui-stage-line\) > :not\(:last-child\) \{\s*flex-shrink: 1000/);
    expect(rule('.msui-stage-tools')).toMatch(/flex: none/);
    // the row no longer wraps above the toolbar, the status no longer onto a second line
    expect(rule('.msui-stage-row')).not.toMatch(/wrap/);
    expect(rule('.msui-stage-status')).not.toMatch(/flex-wrap/);
    // the top-right column scrolls in its column, never cut, and the lead yields to it
    const topRight = rule('.msui-stage-topRight');
    expect(topRight).toMatch(/flex: none/);
    expect(topRight).toMatch(/overflow-y: auto/);
    expect(rule('.msui-stage-lead')).toMatch(/flex: 0 (1 )?auto/);
  });

  it('the toolbar line sits on the insets, and the chrome under it starts past it while it draws anything', () => {
    const toolbar = rule('.msui-stage-toolbar');
    expect(toolbar).toMatch(/top: calc\(var\(--msui-stage-inset-top\) \+ var\(--msui-stage-edge\)\)/);
    expect(toolbar).toMatch(/height: var\(--msui-stage-line\)/);
    expect(rule('.msui-stage-stage')).toMatch(/--msui-stage-line: calc\(9 \* var\(--msui-unit\)\)/);
    expect(css).toMatch(
      /\.msui-stage-stage:has\( ?> \.msui-stage-ink > \.msui-stage-toolbar > \*\) \{\s*--msui-stage-toolbar-room: calc\(var\(--msui-stage-line\) \+ var\(--msui-stage-edge\)\)/,
    );
    // the chip over the canvas too
    expect(rule('.msui-stage-hint')).toMatch(/--msui-stage-toolbar-room/);
  });

  it('a cut item shows its whole text on hover: marked as the pointer comes, unless it names itself', () => {
    const { root } = narrow();
    const over = (el: Element) => el.dispatchEvent(new Event('pointerover', { bubbles: true }));
    const status = root.querySelector('[data-item="status"]')!;
    over(status);
    expect(status.hasAttribute('data-tip-overflow')).toBe(true);
    const titled = root.querySelector('[data-item="a"]')!;
    titled.setAttribute('title', 'first, whole');
    over(titled);
    expect(titled.hasAttribute('data-tip-overflow')).toBe(false);
    const corner = root.querySelector('[data-item="corner"]')!;
    over(corner);
    expect(corner.hasAttribute('data-tip-overflow')).toBe(false);
    // a lead item, cut on its own
    const lead = root.querySelector('[data-item="lead2"]')!;
    over(lead);
    expect(lead.hasAttribute('data-tip-overflow')).toBe(true);
  });
});

describe('the Slots story', () => {
  it('every slot of the story on its line, the corner on none; the row slots follow their toggle', () => {
    const container = document.createElement('div');
    document.body.append(container);
    disposers.push(render(() => <SlotsDemo width={480} />, container));
    const slot = (id: string) => container.querySelector<HTMLElement>(`[data-slot="${id}"]`);
    for (const id of ['toolbar', 'lead', 'status', 'rowA', 'rowB'] as const) {
      expect(slot(id)?.textContent).toBe(SlotText[id]);
      const cutBy = id === 'lead' ? 'msui-stage-lead' : 'msui-stage-line';
      expect(slot(id)?.parentElement?.classList.contains(cutBy), id).toBe(true);
    }
    expect(slot('corner')?.closest('.msui-stage-line')).toBeNull();
    const rows = [...container.querySelectorAll('button')].find((b) => b.textContent?.trim() === 'Row slots')!;
    rows.click();
    flush();
    expect(slot('rowA')).toBeNull();
    expect(slot('rowB')).toBeNull();
  });
});
