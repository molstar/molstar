/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { afterEach, describe, expect, it, vi } from 'vitest';
import type { CommandFormat } from '../../types.js';
import { flush } from '../../../dom/index.js';
import { cutWords } from '../../../styles/cut.js';
import { classes } from '../_generated/command-menu.module.css.js';
import { manager, mount, tick } from './fixture.js';

// The menu's rows (commands §5.1, §5.3): the second control, the explanation, a not-found line, a row's thumbnail and
// description, the anchored placement locked to its group, "Open in …" from the host.

afterEach(() => {
  document.body.innerHTML = '';
});

const target: CommandFormat<object> = {
  control: (text) =>
    text.includes(' ')
      ? {
          label: 'Language',
          options: [
            ['pymol', 'PyMOL'],
            ['vmd', 'VMD'],
          ],
          default: 'pymol',
        }
      : undefined,
  check: (text) =>
    text === 'Z' ? { ok: false, message: 'No strand Z.', notFound: true } : { ok: true, value: text.trim() },
  complete: (text, _ctx, language) =>
    text.includes(' ')
      ? [{ value: text, label: text, explanation: `Read as ${language ?? 'pymol'}: beads named TAG.` }]
      : [],
};

function sentence() {
  const m = manager(
    [
      {
        id: 'look.show',
        title: 'Show',
        category: 'Look',
        params: () => ({ target: PD.Text('') }),
        fields: { target: { format: 'target' } },
        run: () => ({}),
      },
    ],
    { formats: { get: () => target } },
  );
  m.open('look.show');
  const t = mount({ manager: m, openIn: () => ({ title: 'Scene › Components', open: () => {} }) });
  flush();
  return { m, t };
}

describe('the sentence’s rows', () => {
  it("a format's second control shows while it applies, and picking a value reads the text by it", () => {
    const { m, t } = sentence();
    const field = () => t.container.querySelector<HTMLButtonElement>('button[aria-label="Language"]');
    expect(field()).toBeNull();
    t.type('name TAG');
    // a language picked once per query: a select, never a strip (styles §5, when a strip fits)
    expect(t.container.querySelector('[role=radiogroup]')).toBeNull();
    expect(field()!.getAttribute('aria-haspopup')).toBe('listbox');
    expect(field()!.textContent).toContain('PyMOL');
    field()!.click();
    flush();
    const vmd = [...document.querySelectorAll<HTMLElement>('[role=option]')].find((b) => b.textContent === 'VMD')!;
    vmd.click();
    flush();
    expect(m.active.value?.control.value?.value).toBe('vmd');
  });

  it('a language picked keeps the menu: open, the sentence kept, the focus back in the input; Esc closes the list first', async () => {
    const { m, t } = sentence();
    t.input().focus();
    t.type('name TAG');
    const field = () => t.container.querySelector<HTMLButtonElement>('button[aria-label="Language"]')!;
    const listOpen = () =>
      [...document.querySelectorAll<HTMLElement>('[role=option]')].some((o) => o.textContent === 'VMD');
    // a press on the field keeps the focus where it is (the input), as a press anywhere in the control
    const down = new MouseEvent('mousedown', { bubbles: true, cancelable: true });
    field().dispatchEvent(down);
    expect(down.defaultPrevented).toBe(true);
    field().click();
    flush();
    await tick();
    expect(listOpen()).toBe(true);
    [...document.querySelectorAll<HTMLElement>('[role=option]')].find((o) => o.textContent === 'VMD')!.click();
    flush();
    expect(m.active.value?.control.value?.value).toBe('vmd');
    expect(t.closed()).toBe(0);
    expect(t.input().value).toBe('name TAG');
    expect(document.activeElement).toBe(t.input());
    // Esc: the list first, the menu still open; again: the menu
    field().click();
    flush();
    await tick();
    expect(listOpen()).toBe(true);
    t.key('Escape', {}, document.activeElement!);
    expect(listOpen()).toBe(false);
    expect(t.closed()).toBe(0);
    expect(document.activeElement).toBe(t.input());
    expect(t.input().value).toBe('name TAG');
    // then the menu's own steps: the sentence left (commands §5.3), then the menu closed
    t.key('Escape');
    expect(t.closed()).toBe(0);
    t.key('Escape');
    expect(t.closed()).toBe(1);
  });

  it("the highlighted choice's explanation is drawn under the list, whole", () => {
    const { t } = sentence();
    t.type('name TAG');
    t.key('ArrowDown');
    expect(t.container.textContent).toContain('Read as pymol: beads named TAG.');
  });

  it('a text that reads but names nothing is a warning line, not an error', () => {
    const { t } = sentence();
    t.type('Z');
    t.key('Enter');
    const line = t.container.querySelector('[role=alert]')!;
    expect(line.textContent).toContain('No strand Z.');
    expect(line.getAttribute('data-tone')).toBe('warning');
  });

  it("the host's place for a command is offered as Open in … (⌥↵)", () => {
    const { t } = sentence();
    expect(t.container.textContent).toContain('Scene › Components');
    expect(t.container.textContent).toContain('open Scene › Components');
  });
});

describe('the list’s rows', () => {
  it("a row's thumbnail replaces its icon; its description is its meta, no tooltip; a preset's wins", () => {
    const m = manager([
      {
        id: 'preset.apply',
        title: 'Apply preset',
        category: 'Preset',
        icon: 'layers',
        thumbnail: 'data:image/png;base64,AAAA',
        description: 'Outline by strand, clusters as lines',
        presets: () => [{ id: 'surface', title: 'Surface', values: {}, description: 'A smooth surface' }],
        run: () => ({}),
      },
    ]);
    const t = mount({ manager: m });
    const row = t.options().find((r) => r.textContent?.includes('Apply preset'))!;
    expect(row.querySelector('img')?.getAttribute('src')).toBe('data:image/png;base64,AAAA');
    expect(row.querySelector('svg')).toBeNull();
    expect(row.textContent).toContain('Outline by strand, clusters as lines');
    // no tooltip over what the menu sits on (a preview draws there): the description whole is the menu's detail line
    expect(row.hasAttribute('data-tip')).toBe(false);
    expect(row.getAttribute('aria-description')).toBe('Outline by strand, clusters as lines');
    t.type('apply preset surface');
    const preset = t.options().find((r) => r.textContent?.includes('Surface'))!;
    expect(preset.textContent).toContain('A smooth surface');
  });

  it("a row's label keeps its width; its description stays in its own cell, cut, whole in its tip", () => {
    const long = 'Outline by strand, clusters as lines, waters hidden, the rest as a soft surface';
    const m = manager([
      { id: 'preset.auto', title: 'Automatic', category: 'Preset', description: long, run: () => ({}) },
    ]);
    const t = mount({ manager: m });
    const row = t.options().find((r) => r.textContent?.includes('Automatic'))!;
    const [slot, title, meta] = [...row.children] as HTMLElement[];
    expect(slot.className).toBe(classes.rowSlot);
    expect(title.className).toBe(classes.rowTitle);
    // cut after a whole word, the whole text its own and its tip's (styles §10)
    expect(meta.classList.contains(classes.rowMeta)).toBe(true);
    expect(meta.textContent).toBe(long);
    expect(meta.dataset.words).toBe(cutWords(long));
    expect(meta.hasAttribute('data-tip-overflow')).toBe(true);
    expect(meta.hasAttribute('title')).toBe(false);
    const css = readFileSync(path.resolve(import.meta.dirname, '../_generated/command-menu.module.css.ts'), 'utf8');
    const rule = (name: string) => new RegExp(`^\\.${name} \\{([^}]*)\\}`, 'm').exec(css)?.[1] ?? '';
    // the label's column is never narrower than the label; the meta's may shrink to nothing
    expect(rule(classes.row)).toMatch(
      /grid-template-columns: var\(--msui-icon-slot\) minmax\(max-content, 1fr\) minmax\(0, auto\)/,
    );
    const metaRule = rule(classes.rowMeta);
    expect(metaRule).toMatch(/min-width: 0/);
    // a box placed at its cell's end spills past the cell's start, over the label
    expect(metaRule).not.toMatch(/justify-self: end/);
  });

  it('anchored, it floats under its button, follows it, and closes with it (popover §1)', async () => {
    const anchor = document.body.appendChild(document.createElement('button'));
    let left = 40;
    anchor.getBoundingClientRect = () =>
      ({ left, right: left + 30, top: 10, bottom: 40, width: 30, height: 30 }) as DOMRect;
    const onClose = vi.fn();
    const t = mount({ manager: manager([]), placement: 'anchored', anchor, onClose });
    await Promise.resolve();
    const menu = t.container.querySelector<HTMLElement>('[data-msui-command-menu]')!;
    expect(menu.style.transform).toBe('translate(40px, 40px)');
    left = 90;
    window.dispatchEvent(new Event('resize'));
    expect(menu.style.transform).toBe('translate(90px, 40px)');
    anchor.remove();
    await Promise.resolve();
    expect(onClose).toHaveBeenCalledOnce();
  });

  it('anchored under its button, the menu stays in its group: ⌫ on the empty input does not go up', () => {
    const m = manager([{ id: 'a.one', title: 'One', category: 'A', group: 'g', run: () => ({}) }]);
    m.registerGroups([{ id: 'g', title: 'Group' }]);
    const anchor = document.createElement('button');
    document.body.append(anchor);
    const t = mount({ manager: m, group: 'g', placement: 'anchored', anchor });
    expect(t.container.querySelector('[data-placement=anchored]')).not.toBeNull();
    t.key('Backspace');
    expect(t.input().getAttribute('placeholder')).toBe('Search in Group');
    const free = mount({ manager: m, group: 'g' });
    free.key('Backspace');
    expect(free.input().getAttribute('placeholder')).toBe('Search commands, or type ? for help');
  });
});

describe('what closes it (commands §5.1)', () => {
  const setup = () => {
    const m = manager([
      {
        id: 'look.tint',
        title: 'Tint',
        category: 'Look',
        params: () => ({ color: PD.Text('red') }),
        defaults: () => ({ color: 'red' }),
        run: () => ({}),
      },
    ]);
    return { m, t: mount({ manager: m }) };
  };

  it("its own sentence's done closes it", async () => {
    const { m, t } = setup();
    m.open('look.tint');
    flush();
    t.key('Enter');
    await new Promise((r) => setTimeout(r, 0));
    expect(t.closed()).toBe(1);
  });

  it('back at the list, the same command run by a host does not close it', async () => {
    const { m, t } = setup();
    m.open('look.tint');
    flush();
    t.key('Escape');
    expect(m.active.value).toBeUndefined();
    expect(await m.run('look.tint', { color: 'blue' })).toMatchObject({ ok: true });
    flush();
    expect(t.closed()).toBe(0);
  });
});

describe('a row’s keys', () => {
  it('several keys per command: the first, "+N", every one in its title', () => {
    const m = manager([
      { id: 'cam.back', title: 'Previous camera', category: 'Camera', shortcut: { key: 'b' }, run: () => ({}) },
    ]);
    m.keymap.setApp({ 'cam.back': [{ key: 'b' }, { key: 'arrowleft', alt: true }] });
    const t = mount({ manager: m });
    flush();
    t.type('previous');
    const caps = t.container.querySelector(`[role=option] .${classes.rowEnd}`) as HTMLElement;
    expect(caps.textContent).toBe('B+1');
    expect(caps.title).toMatch(/^B or (⌥←|Alt\+←)$/);
  });
});

describe('the detail line (commands §5.1)', () => {
  const detail = (t: ReturnType<typeof mount>) =>
    t.container.querySelector<HTMLElement>('[data-menu-detail]')?.textContent ?? undefined;

  it("the highlighted row's description whole while its count stands in its meta; none while the meta shows it", async () => {
    const m = manager(
      [
        {
          id: 'preset.outline',
          title: 'Body outline',
          category: 'Preset',
          group: 'preset',
          description: 'Outline for the bodies, nothing else',
          count: async () => '1 component',
          run: () => ({}),
        },
        {
          id: 'preset.other',
          title: 'Other',
          category: 'Preset',
          group: 'preset',
          description: 'Short',
          run: () => ({}),
        },
      ],
      { browseDelay: 0 },
    );
    m.registerGroups([{ id: 'preset', title: 'Preset' }]);
    const t = mount({ manager: m, group: 'preset' });
    await tick();
    // counted once the person moves to it (commands §5.1)
    t.options()[0]!.dispatchEvent(new Event('pointermove', { bubbles: true }));
    await tick();
    await tick();
    flush();
    const first = t.options()[0];
    expect(first.textContent).toContain('1 component');
    expect(detail(t)).toBe('Outline for the bodies, nothing else');
    // the next row's meta shows its description: no line
    t.key('ArrowDown');
    await tick();
    flush();
    expect(detail(t)).toBeUndefined();
  });

  it('a description cut in its row is the line, whole', () => {
    const long = 'Outline by strand, clusters as lines, waters hidden, the rest as a soft surface';
    const m = manager([
      { id: 'preset.auto', title: 'Automatic', category: 'Preset', description: long, run: () => ({}) },
    ]);
    // jsdom lays nothing out: the meta reads as cut by a width over its box
    const meta = Object.getOwnPropertyDescriptor(HTMLElement.prototype, 'scrollWidth');
    Object.defineProperty(HTMLElement.prototype, 'scrollWidth', {
      configurable: true,
      get(this: HTMLElement) {
        return this.classList.contains(classes.rowMeta) ? 200 : 0;
      },
    });
    try {
      const t = mount({ manager: m });
      t.type('auto');
      expect(detail(t)).toBe(long);
      // the input is described by it (the option has its own description; a live region would say it twice)
      const id = t.input().getAttribute('aria-describedby');
      expect(id).toBeTruthy();
      expect(t.container.querySelector(`#${id}`)?.textContent).toBe(long);
    } finally {
      if (meta) Object.defineProperty(HTMLElement.prototype, 'scrollWidth', meta);
      else delete (HTMLElement.prototype as { scrollWidth?: number }).scrollWidth;
    }
  });
  it('measured again after the frame: a meta cut once laid out shows the line', async () => {
    const long = 'Outline by strand, clusters as lines, waters hidden, the rest as a soft surface';
    const m = manager([
      { id: 'preset.auto', title: 'Automatic', category: 'Preset', description: long, run: () => ({}) },
    ]);
    let width = 0;
    const meta = Object.getOwnPropertyDescriptor(HTMLElement.prototype, 'scrollWidth');
    Object.defineProperty(HTMLElement.prototype, 'scrollWidth', {
      configurable: true,
      get(this: HTMLElement) {
        return this.classList.contains(classes.rowMeta) ? width : 0;
      },
    });
    try {
      const t = mount({ manager: m });
      t.type('auto');
      expect(detail(t)).toBeUndefined();
      // laid out after the row rendered: cut
      width = 200;
      await new Promise((r) => requestAnimationFrame(() => r(undefined)));
      flush();
      expect(detail(t)).toBe(long);
    } finally {
      if (meta) Object.defineProperty(HTMLElement.prototype, 'scrollWidth', meta);
      else delete (HTMLElement.prototype as { scrollWidth?: number }).scrollWidth;
    }
  });
});
