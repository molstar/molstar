/** @jsxImportSource @molstar/ui/dom */
// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type Choices, DefaultChoices } from '@molstar/mvs-stories/view';
import type { StructPlugin, StructPluginInternals } from '@molstar/struct-plugin';
import { until } from '@molstar/test-harness/wait';
import { axeViolations } from '@molstar/ui/testing/axe';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { startApp } from '../app.js';
import { testStoryPlugin, Gone, Here, story, web } from './kit.js';

// The page in each state a reader meets (no layout and no drawing here: those are looked at).

const Address = 'https://stories.example.org/s.mvsj';
const Two = story('How it binds', [
  { key: 'intro', title: 'Intro', description: 'The first words.' },
  { key: 'pocket', title: 'The pocket', description: '# In the pocket\n\nThe second words.' },
]);

let app: HTMLElement;
let end: (() => void) | undefined;
let plugin: StructPlugin | undefined;
beforeEach(() => {
  app = document.body.appendChild(document.createElement('div'));
});
afterEach(() => {
  end?.();
  end = undefined;
  plugin = undefined;
  localStorage.clear();
  history.replaceState(null, '', '/');
  document.body.replaceChildren();
});

function start(search: string, net = web(), choices: Partial<Choices> = {}) {
  history.replaceState(null, '', `/${search}`);
  end = startApp(app, {
    choices: { ...DefaultChoices, ...choices },
    canvas: async () => {
      plugin = await testStoryPlugin(net.assets);
      return { plugin, dispose: async () => plugin!.dispose() } as never;
    },
  });
  return net;
}
const $ = (selector: string) => app.querySelector<HTMLElement>(selector);
const button = (name: string | RegExp, within: ParentNode = app) => {
  const all = [...within.querySelectorAll<HTMLElement>('button, [role^="menuitem"]')];
  const nameOf = (b: HTMLElement) => b.getAttribute('aria-label') ?? b.textContent ?? '';
  const b = all.find((x) => (typeof name === 'string' ? nameOf(x).trim() === name : name.test(nameOf(x))));
  if (!b) throw new Error(`no ${name} in ${all.map(nameOf).join(' | ')}`);
  return b;
};
const words = () => $('.stories-body')?.textContent ?? '';
const isOpen = () => !!$('.stories-back');
const press = (key: string, on: Element = document.body) => {
  const e = new KeyboardEvent('keydown', { key, bubbles: true, cancelable: true });
  on.dispatchEvent(e);
  return e.defaultPrevented;
};

describe('the page of a story', () => {
  it('waits, tells it, goes on and back, and names the tab', async () => {
    start(`?story-url=${Address}`, web({ [Address]: Two }));
    expect($('.stories-wait')).not.toBeNull();
    await until(isOpen);
    expect($('.stories-wait')).toBeNull();
    expect(document.title).toBe('How it binds · Mol* Stories');
    expect($('.stories-name')!.textContent).toBe('How it binds');
    expect($('h1')!.textContent).toBe('Intro');
    expect(location.hash).toBe('');
    expect(await axeViolations(app)).toBe('');
    // the arrow says what comes, the text not again
    expect(words()).not.toContain('Next');
    button('Next: The pocket').click();
    await until(() => words().includes('The second words.'));
    // (its own heading, not its title over it)
    expect([...app.querySelectorAll('.stories-body :is(h1, h2, h3)')].map((h) => h.textContent)).toEqual([
      'In the pocket',
    ]);
    expect(location.hash).toBe('#pocket');
    // the story's words are the last thing in its text
    expect(app.querySelectorAll('.stories-body button')).toHaveLength(0);
    button('Previous: Intro').click();
    await until(() => words().includes('The first words.'));
  });

  it('opens at the step of the address', async () => {
    start(`?story-url=${Address}#pocket`, web({ [Address]: Two }));
    await until(isOpen);
    expect(words()).toContain('The second words.');
  });

  it('tells the text while the scene is read; no way on until it is there', async () => {
    let answer = () => {};
    const held = new Promise<void>((r) => (answer = r));
    let isFirst = true;
    // (the document at once, its files later)
    const wait = () => {
      const first = isFirst;
      isFirst = false;
      return first ? Promise.resolve() : held;
    };
    start(`?story-url=${Address}`, web({ [Address]: Two }, wait));
    await until(() => words().includes('The first words.'));
    expect(isOpen()).toBe(false);
    expect($('.stories-foot button[aria-label^="Next"]')).toBeNull();
    expect($('.stories-foot')!.hasAttribute('data-coming')).toBe(true);
    expect(press('ArrowRight')).toBe(true);
    answer();
    await until(isOpen);
    expect(words()).toContain('The first words.');
    button('Next: The pocket');
    expect($('.stories-foot')!.hasAttribute('data-coming')).toBe(false);
  });

  it('a step asked for is told at once, its scene later; the last one asked for wins', async () => {
    let answer = () => {};
    let held: Promise<void> | undefined;
    const at = (n: number) => `https://stories.example.org/${n}.bcif`;
    const steps = [0, 1, 2].map((n) => ({ key: `k${n}`, title: `T${n}`, description: `Words ${n}.`, url: at(n) }));
    const net = web({ [Address]: story('S', steps) }, async () => held);
    for (const n of [0, 1, 2]) net.served[at(n)] = net.served[Here];
    start(`?story-url=${Address}`, net);
    await until(isOpen);
    held = new Promise<void>((r) => (answer = r));
    const place = () => $('[data-position-list]')!.textContent;
    button(/^Next/, $('.stories-foot')!).click();
    await until(() => words().includes('Words 1.'));
    expect(place()).toContain('2 / 3');
    expect(plugin!.models.snapshots.current.value).toBe('k0');
    press('ArrowRight');
    await until(() => words().includes('Words 2.'));
    expect(place()).toContain('3 / 3');
    answer();
    await plugin!.settle({ frames: false });
    expect(plugin!.models.snapshots.current.value).toBe('k2');
    expect(words()).toContain('Words 2.');
    expect(location.hash).toBe('#k2');
  });

  it('says why it could not open, and opens at the next try', async () => {
    const net = start(`?story-url=${Address}`);
    await until(() => !!$('.stories-text [role="alert"]'));
    expect($('.stories-text [role="alert"]')!.textContent).toContain('The story could not be opened.');
    expect($('.stories-wait')).toBeNull();
    expect(await axeViolations(app)).toBe('');
    net.served[Address] = Two;
    button('Try again').click();
    await until(isOpen);
    expect($('.stories-text [role="alert"]')).toBeNull();
  });

  it('tells a step whose file is gone, says which, and reads it again', async () => {
    const net = start(
      `?story-url=${Address}`,
      web({ [Address]: story('S', [{ key: 'a', title: 'A', description: 'The words.', url: Gone }]) }),
    );
    await until(() => !!$('.stories-trouble'));
    expect($('.stories-trouble')!.textContent).toContain('gone.bcif');
    expect(words()).toContain('The words.');
    expect(await axeViolations(app)).toBe('');
    net.served[Gone] = net.served[Here];
    button('Try again').click();
    await until(() => isOpen() && !$('.stories-trouble'));
  });

  it('a story without words is its scene alone', async () => {
    start(`?story-url=${Address}`, web({ [Address]: story(undefined, [{ key: 'a' }]) }));
    await until(isOpen);
    expect($('.stories-page')!.dataset.layout).toBe('scene');
    expect(document.title).toBe('Mol* Stories');
    // no text to hold them: its tools over the picture, and none to show a text that is not there
    expect($('.stories-tools .stories-back')).not.toBeNull();
    expect($('.stories-header .stories-back')).toBeNull();
    expect($('.stories-show')).toBeNull();
    button('More').click();
    expect(() => button('Hide the text', document)).toThrow();
  });

  it('nothing over the picture while the text is there; hidden, its tools come to a corner, whole when somebody is near', async () => {
    start(`?story-url=${Address}`, web({ [Address]: Two }));
    await until(isOpen);
    const names = (where: string) =>
      [...app.querySelectorAll(`${where} button`)].map((b) => b.getAttribute('aria-label'));
    expect($('.stories-tools')).toBeNull();
    expect(names('.stories-header')).toEqual(["Back to the step's view", 'View', 'Export', 'More']);
    button('More').click();
    button('Hide the text', document).click();
    await until(() => !!$('.stories-tools'));
    expect(names('.stories-header')).toEqual([]);
    expect(names('.stories-tools')).toEqual(['Show the text', "Back to the step's view", 'View', 'Export', 'More']);
    expect(document.activeElement).toBe(button('Show the text'));
    expect(await axeViolations(app)).toBe('');
    const tools = $('.stories-tools')!;
    tools.getBoundingClientRect = () => new DOMRect(700, 10, 200, 32);
    const at = (type: string, clientX: number, clientY: number, pointerType = 'mouse') => {
      const e = new MouseEvent(type, { bubbles: true, clientX, clientY });
      $('.stories-canvas')!.dispatchEvent(Object.assign(e, { pointerType }));
      return tools.dataset.near;
    };
    expect(at('pointermove', 100, 500)).toBeUndefined();
    expect(at('pointermove', 650, 100)).toBe('');
    expect(at('pointermove', 100, 500)).toBeUndefined();
    expect(at('pointerdown', 100, 500, 'touch')).toBe('');
    button('Show the text').click();
    await until(() => !$('.stories-tools'));
    expect(document.activeElement).toBe(button('More'));
  });
});

describe('its keys', () => {
  it('← → a step; the others the text; none in a field, with a modifier, or taken before', async () => {
    start(`?story-url=${Address}`, web({ [Address]: Two }));
    await until(isOpen);
    const text = $('.stories-scroll [role="region"]')!;
    const scrolled = vi.fn();
    text.scrollBy = scrolled as never;
    for (const key of ['ArrowDown', ' ', 'PageUp']) expect(press(key)).toBe(true);
    expect(scrolled).toHaveBeenCalledTimes(3);
    // the text scrolls itself; a button is pressed by Space
    expect(press('ArrowDown', text)).toBe(false);
    expect(press(' ', button("Back to the step's view"))).toBe(false);
    const field = app.appendChild(document.createElement('input'));
    expect(press('ArrowRight', field)).toBe(false);
    field.remove();
    expect(press('x')).toBe(false);
    press('ArrowRight');
    await until(() => words().includes('The second words.'));
    // it stops at its end
    press('ArrowRight');
    await plugin!.settle({ frames: false });
    expect(words()).toContain('The second words.');
    press('ArrowLeft');
    await until(() => words().includes('The first words.'));
  });

  it('`wrap`, turned in `choices.ts`, goes round', async () => {
    start(`?story-url=${Address}#pocket`, web({ [Address]: Two }), { wrap: true });
    await until(isOpen);
    press('ArrowRight');
    await until(() => words().includes('The first words.'));
  });
});

describe('its menu', () => {
  const open = () => {
    button('More').click();
    return document.querySelector<HTMLElement>('[role="menu"]')!;
  };
  it('sets the text and the theme, and leads to the editor', async () => {
    const opened = vi.spyOn(window, 'open').mockReturnValue(null);
    start('?story-id=abc', web({ 'https://stories.molstar.org/api/story/abc/data': Two }));
    await until(isOpen);
    button('Large', open()).click();
    expect($('.stories-page')!.dataset.text).toBe('large');
    button('Dark', open()).click();
    expect($('.stories-page')!.getAttribute('data-msui-theme')).toBe('dark');
    expect(document.documentElement.getAttribute('data-msui-theme')).toBe('dark');
    button(/^Edit in MolViewStories/, open()).click();
    expect(opened.mock.calls.map((c) => [String(c[0]).split('?')[0], c[2]])).toEqual([
      ['https://molstar.org/mol-view-stories/builder', 'noopener'],
    ]);
    expect(() => button(/Viewer|Download/, open())).toThrow();
  });

  it('keeps to itself in somebody’s page, and offers only what there is', async () => {
    start('?example=kinase&embed=1&theme=dark');
    const menu = open();
    expect(() => button(/^Edit in MolViewStories/, menu)).toThrow();
    // nor a line over nothing
    const rows = [...menu.querySelectorAll('[role="separator"], [role^="menuitem"]')];
    expect(rows.at(-1)!.getAttribute('role')).not.toBe('separator');
    expect(menu.textContent).not.toContain('MolViewStories');
    button('Light', menu).click();
    expect(Object.keys(localStorage)).toEqual([]);
  });
});

describe('View and Export', () => {
  const dialog = () => document.querySelector<HTMLElement>('[role="dialog"]');
  const open = async (name: string) => {
    button(name).click();
    await until(() => !!dialog()?.querySelector('.stories-panel'));
    return dialog()!;
  };

  it('lays the reader’s look over the story, from step to step, and takes it back', async () => {
    start(`?story-url=${Address}`, web({ [Address]: Two }));
    await until(isOpen);
    const { canvas } = plugin!.models;
    const view = await open('View');
    expect(await axeViolations(view)).toBe('');
    const reset = button("Reset to the story's", view) as HTMLButtonElement;
    expect(reset.disabled).toBe(true);
    button('Dark', view).click();
    view.querySelector<HTMLElement>('[role="switch"][aria-label="Outlines"]')!.click();
    await until(() => canvas.drawnLook().value.outline.on);
    expect(canvas.drawnLook().value.background.color).toBe(0x17191d);
    button('Next: The pocket').click();
    await until(() => words().includes('The second words.'));
    expect(canvas.drawnLook().value.background.color).toBe(0x17191d);
    expect(canvas.committedLook().value.outline.on).toBe(false);
    expect(reset.disabled).toBe(false);
    reset.click();
    await until(() => !canvas.drawnLook().value.outline.on);
    expect(canvas.shownLook().value).toEqual({});
  });

  /** `video.export` in place of the encoder: it ends when it is stopped, and puts back the step it began at, as it does. */
  const filming = () => {
    const { commands } = plugin!;
    const run = commands.run.bind(commands) as (...a: unknown[]) => Promise<unknown>;
    const seen: { signal?: AbortSignal } = {};
    vi.spyOn(commands, 'run').mockImplementation((async (id: string, args: object, o: { signal: AbortSignal }) => {
      if (id !== 'video.export') return run(id, args, o);
      seen.signal = o.signal;
      const { snapshot } = (plugin as StructPluginInternals).host.engine.managers;
      const from = snapshot.state.current!;
      await new Promise<void>((r) => o.signal.addEventListener('abort', () => r()));
      await new Promise((r) => setTimeout(r, 20));
      snapshot.setCurrent(from);
      plugin!.models.snapshots.sync();
      return { ok: false, code: 'aborted', message: 'Stopped' };
    }) as never);
    return seen;
  };
  const film = async () => {
    const box = await open('Export');
    button('Video', box).click();
    button('Save the video', box).click();
  };

  it('a video ends with its panel', async () => {
    start(`?story-url=${Address}`, web({ [Address]: Two }));
    await until(isOpen);
    const seen = filming();
    await film();
    await until(() => !!seen.signal);
    expect(seen.signal!.aborted).toBe(false);
    button('Export').click();
    await until(() => !dialog());
    expect(seen.signal!.aborted).toBe(true);
  });

  it('a step the reader goes to ends a video, and stays', async () => {
    start(`?story-url=${Address}`, web({ [Address]: Two }));
    await until(isOpen);
    const seen = filming();
    await film();
    await until(() => !!seen.signal);
    button(/^Next/, $('.stories-foot')!).click();
    await until(() => seen.signal!.aborted);
    await new Promise((r) => setTimeout(r, 80));
    await plugin!.settle({ frames: false });
    expect(plugin!.models.snapshots.current.value).toBe('pocket');
    expect(words()).toContain('The second words.');
  });

  it('gives the story’s own file as it came', async () => {
    const saved: Blob[] = [];
    vi.spyOn(URL, 'createObjectURL').mockImplementation((b) => (saved.push(b as Blob), 'blob:x'));
    URL.revokeObjectURL ??= () => {};
    let named = '';
    vi.spyOn(HTMLAnchorElement.prototype, 'click').mockImplementation(function (this: HTMLAnchorElement) {
      named = this.download;
    });
    start(`?story-url=${Address}`, web({ [Address]: Two }));
    await until(isOpen);
    const box = await open('Export');
    expect(await axeViolations(box)).toBe('');
    button('Story', box).click();
    button('Save the story', box).click();
    await until(() => saved.length === 1);
    const bytes = new FileReader();
    bytes.readAsText(saved[0]);
    await until(() => bytes.readyState === 2);
    expect(bytes.result).toBe(Two);
    expect(named).toMatch(/\.mvsj$/);
  });
});

describe('no story in the address', () => {
  it('says what this is, with stories to open: not an error', async () => {
    start('');
    expect($('h1')!.textContent).toBe('Stories you can turn around');
    const links = [...app.querySelectorAll<HTMLAnchorElement>('.about-story')].map((a) => a.getAttribute('href'));
    expect(links.length).toBe(6);
    expect(links.every((l) => /^\?example=[a-z0-9-]+$/.test(l!))).toBe(true);
    expect(await axeViolations(app)).toBe('');
    expect($('.stories-page')).toBeNull();
  });

  it('an example that is not there is said', async () => {
    start('?example=none');
    await until(() => !!$('.stories-text [role="alert"]'));
    expect($('.stories-text [role="alert"]')!.textContent).toContain('There is no example "none".');
  });
});
