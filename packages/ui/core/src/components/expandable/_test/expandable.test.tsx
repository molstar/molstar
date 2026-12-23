/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { activity, flush, Motion, onCleanup, render } from '../../../dom/index.js';
import { Expandable } from '../expandable.js';

afterEach(() => {
  document.body.innerHTML = '';
});

/** Past the next frame (`markReveal`'s check: a rAF, or a timer where there is none). */
const nextFrame = () => new Promise((r) => setTimeout(r, 40));

function mount(node: () => Node) {
  const container = document.createElement('div');
  document.body.append(container);
  const dispose = render(node, container);
  flush();
  const header = () => container.querySelector<HTMLButtonElement>('button')!;
  const body = () => container.querySelector<HTMLElement>('[role="region"]')!;
  return { container, dispose, header, body };
}

describe('Expandable', () => {
  it('is a disclosure: a button in a heading, expanded state, controlling a region named by it', () => {
    const m = mount(() => <Expandable title="Background">{() => <p>body</p>}</Expandable>);
    const heading = m.container.querySelector('[role="heading"]')!;
    expect(heading.getAttribute('aria-level')).toBe('3');
    expect(heading.contains(m.header())).toBe(true);
    expect(m.header().getAttribute('aria-expanded')).toBe('false');
    expect(m.header().getAttribute('aria-controls')).toBe(m.body().id);
    expect(m.body().getAttribute('aria-labelledby')).toBe(m.header().id);
    expect(m.body().hidden).toBe(true);
    m.dispose();
  });

  it('renders the body on first open (lazy), then keeps it, inert and paused while closed', () => {
    let renders = 0;
    const label = new State('one');
    const m = mount(() => (
      <Expandable title="Lighting">
        {() => {
          renders++;
          return <p>{label}</p>;
        }}
      </Expandable>
    ));
    expect(renders).toBe(0);
    m.header().click();
    flush();
    expect(renders).toBe(1);
    expect(m.body().hidden).toBe(false);
    expect(m.body().textContent).toBe('one');
    expect(m.container.firstElementChild!.hasAttribute('data-open')).toBe(true);
    m.header().click();
    flush();
    expect(m.body().hidden).toBe(true);
    expect(m.body().querySelector('p')!.hasAttribute('inert')).toBe(true);
    // Paused: closed, it writes nothing; opened again, the current value, without rendering anew.
    label.set('two');
    flush();
    expect(m.body().textContent).toBe('one');
    m.header().click();
    flush();
    expect(m.body().textContent).toBe('two');
    expect(renders).toBe(1);
    m.dispose();
  });

  it("a State is the host's: pressing sets it, setting it opens and closes; a plain value starts it", () => {
    const open = new State(false);
    const toggles: boolean[] = [];
    const m = mount(() => (
      <Expandable title="Camera" open={open} onToggle={(o) => toggles.push(o)}>
        {() => <p>body</p>}
      </Expandable>
    ));
    m.header().click();
    flush();
    expect(open.value).toBe(true);
    expect(toggles).toEqual([true]);
    expect(m.body().hidden).toBe(false);
    open.set(false);
    flush();
    expect(m.header().getAttribute('aria-expanded')).toBe('false');
    expect(m.body().hidden).toBe(true);
    m.dispose();
    const started = mount(() => (
      <Expandable title="Camera" open>
        {() => <p>body</p>}
      </Expandable>
    ));
    expect(started.body().hidden).toBe(false);
    // The first render stays still: no reveal until the user toggles.
    expect(started.body().hasAttribute('data-reveal')).toBe(false);
    started.dispose();
  });

  it('closing plays back first: the chevron turns at once, the body hides when the closing ends', async () => {
    const saved = Motion.close;
    let finish!: () => void;
    const anim = { finished: new Promise<void>((r) => (finish = r)), cancel: vi.fn() } as unknown as Animation;
    Motion.close = vi.fn(() => anim);
    try {
      const m = mount(() => (
        <Expandable title="Background" open>
          {() => <p>body</p>}
        </Expandable>
      ));
      m.header().click();
      flush();
      expect(Motion.close).toHaveBeenCalledWith(m.body(), 'grow');
      expect(m.header().getAttribute('aria-expanded')).toBe('false');
      expect(m.body().hidden).toBe(false);
      finish();
      await anim.finished;
      await Promise.resolve();
      flush();
      expect(m.body().hidden).toBe(true);
      // Reopened while closing: the closing stops, it stays open.
      m.header().click();
      flush();
      m.header().click();
      flush();
      m.header().click();
      flush();
      expect(anim.cancel).toHaveBeenCalled();
      expect(m.body().hidden).toBe(false);
      m.dispose();
    } finally {
      Motion.close = saved;
    }
  });

  it('eager renders at once; its cleanups run with the panel', () => {
    const cleaned = vi.fn();
    const m = mount(() => (
      <Expandable title="Background" eager>
        {() => {
          onCleanup(cleaned);
          return <p>body</p>;
        }}
      </Expandable>
    ));
    expect(m.body().querySelector('p')).not.toBeNull();
    m.dispose();
    expect(cleaned).toHaveBeenCalledTimes(1);
  });

  it('holds a footer as the last row of its body, rendered and kept with it', () => {
    const m = mount(() => (
      <Expandable title="Geometry" footer={() => <footer>Download</footer>}>
        {() => <p>body</p>}
      </Expandable>
    ));
    expect(m.body().hasAttribute('data-footer')).toBe(true);
    expect(m.body().querySelector('footer')).toBeNull();
    m.header().click();
    flush();
    expect(m.body().lastElementChild?.tagName).toBe('FOOTER');
    expect(m.body().firstElementChild?.tagName).toBe('P');
    m.dispose();
  });

  it('a fixed title keeps the start; its description goes to the end against the chevron, cut with its tooltip', () => {
    const m = mount(() => (
      <Expandable title="Download sample" fixedTitle trailing="From Archive, Model DB">
        {() => <p>body</p>}
      </Expandable>
    ));
    const header = m.header();
    const [line, chevron] = [...header.children];
    const [title, trailing] = [...line.children];
    expect(title.textContent).toBe('Download sample');
    expect(trailing.textContent).toBe('From Archive, Model DB');
    // gone before the title is cut, whole in the line's tooltip (styles §10); the chevron after it, never under it
    expect(line.hasAttribute('data-cut-line')).toBe(true);
    expect(line.hasAttribute('data-tip-overflow')).toBe(true);
    expect(trailing.hasAttribute('data-trails')).toBe(true);
    expect(trailing.hasAttribute('data-tip-part')).toBe(true);
    expect(chevron.tagName.toLowerCase()).toBe('svg');
    expect(m.container.firstElementChild!.hasAttribute('data-title-fixed')).toBe(true);
    // the rule (styles §5): the description takes the room left, aligned to the end, muted
    const css = readFileSync(
      resolve(process.cwd(), 'packages/ui/core/src/components/expandable/expandable.module.css'),
      'utf8',
    );
    expect(/\n\.trailing \{[^}]*text-align: end;/.test(css)).toBe(true);
    expect(/\n\.trailing \{[^}]*color: var\(--msui-text-muted\)/.test(css)).toBe(true);
    m.dispose();
  });

  it("only a person's opening is revealed, once: never a mount open, a restored open state, or a view shown again", () => {
    // a well kept open, its view mounted again (Home left and back): open at once, still
    const kept = new State(true);
    const m = mount(() => (
      <Expandable title="Download file" open={kept}>
        {() => <p>body</p>}
      </Expandable>
    ));
    expect(m.body().hidden).toBe(false);
    expect(m.body().hasAttribute('data-reveal')).toBe(false);
    // the host restores a state (closed, then open again): no reveal either
    kept.set(false);
    flush();
    kept.set(true);
    flush();
    expect(m.body().hidden).toBe(false);
    expect(m.body().hasAttribute('data-reveal')).toBe(false);
    // a person's toggle: closed, then opened by the header, revealed
    m.header().click();
    flush();
    m.header().click();
    flush();
    expect(m.body().hidden).toBe(false);
    expect(m.body().getAttribute('data-reveal')).toBe('');
    // its animation ends: the mark goes, so the body put back or shown again (a kept view, a tab) does not replay it
    m.body().dispatchEvent(new Event('animationend'));
    expect(m.body().hasAttribute('data-reveal')).toBe(false);
    const parent = m.container.parentElement!;
    m.container.remove();
    parent.append(m.container);
    expect(m.body().hasAttribute('data-reveal')).toBe(false);
    m.dispose();
  });

  it('a read-only source the host follows: a press reveals, the source catching up does not', async () => {
    const open = new State(false);
    const m = mount(() => (
      <Expandable title="Options" open={open.asReadonly} onToggle={(o) => open.set(o)}>
        {() => <p>body</p>}
      </Expandable>
    ));
    m.header().click();
    flush();
    expect(m.body().getAttribute('data-reveal')).toBe('');
    // cancelled (hidden mid-way): nothing runs on it by the next frame, so the mark goes
    m.body().dispatchEvent(new Event('animationcancel'));
    await nextFrame();
    expect(m.body().hasAttribute('data-reveal')).toBe(false);
    open.set(false);
    flush();
    open.set(true);
    flush();
    expect(m.body().hasAttribute('data-reveal')).toBe(false);
    m.dispose();
  });

  it('a press while its scope is paused is not kept: a later open from the host is not revealed', () => {
    const active = new State(true);
    const open = new State(false);
    const m = mount(() =>
      activity(active, () => (
        <Expandable title="Options" open={open}>
          {() => <p>body</p>}
        </Expandable>
      )),
    );
    active.set(false);
    flush();
    // pressed while paused: its change waits for the scope; the host closes and opens it again meanwhile
    m.header().click();
    flush();
    open.set(false);
    open.set(true);
    // resumed, it follows the host's open: not the person's press
    active.set(true);
    flush();
    expect(m.body().hidden).toBe(false);
    expect(m.body().hasAttribute('data-reveal')).toBe(false);
    m.dispose();
  });
});

// Consumers: Measure's "Options for every measurement", Clipping's Kept whole, Position and size, Settings, Superpose's
// Options, Scene's inspector sections (the struct viewer).
describe('Expandable concise (a sub-panel’s fold, styles §8.5)', () => {
  it('its label, the chevron after it, what differs after that; its body a form level in, a form keeping its column', () => {
    const { container, header } = mount(() => (
      <Expandable title="Kept whole" variant="concise" trailing="2 changed">
        {() => <p>body</p>}
      </Expandable>
    ));
    expect(container.querySelector('section')!.dataset.variant).toBe('concise');
    const [title, chevron, after] = [...header().children];
    expect(title.textContent).toBe('Kept whole');
    expect(chevron.tagName.toLowerCase()).toBe('svg');
    expect(after.textContent).toBe('2 changed');
    // gone before the title is cut
    expect(after.hasAttribute('data-cut-line')).toBe(true);
    expect(after.firstElementChild!.hasAttribute('data-trails')).toBe(true);
    const css = readFileSync(resolve(import.meta.dirname, '..', '_generated', 'expandable.module.css.ts'), 'utf8');
    const concise = css.slice(css.indexOf('[data-variant="concise"]'));
    expect(concise).toContain('padding-inline-start: var(--msui-form-indent)');
    expect(concise).toContain('--msui-form-level: 1');
    expect(concise).not.toContain('var(--msui-accent)');
  });
});
