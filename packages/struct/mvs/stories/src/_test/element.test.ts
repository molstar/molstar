// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin } from '@molstar/struct-plugin';
import { until } from '@molstar/test-harness/wait';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { createMvsStoryClass, defineMvsStory, type MvsStoryElement, type MvsStoryEventMap } from '../element.js';
import { Gone, story, testStoryPlugin, web } from './kit.js';

// `<mvs-story>` in a page, with no layout and no drawing (those are looked at in a browser).

const Address = 'https://stories.example.org/s.mvsj';
const Two = story('How it binds', [
  { key: 'intro', title: 'Intro', description: 'The first words.' },
  { key: 'pocket', title: 'The pocket', description: 'The second words.' },
]);

let net = web();
const plugins: StructPlugin[] = [];
// (a tag is defined once a page: what it reads is each test's)
const canvas = async () => {
  const plugin = await testStoryPlugin(net.assets);
  plugins.push(plugin);
  return { plugin, dispose: () => plugin.dispose() };
};
defineMvsStory({ canvas });

afterEach(async () => {
  vi.unstubAllGlobals();
  document.body.replaceChildren();
  await new Promise((r) => setTimeout(r));
  plugins.length = 0;
  net = web();
});

type Told = { [K in keyof MvsStoryEventMap]: MvsStoryEventMap[K]['detail'][] };
/** Hears it from the start, as a page that listens before it is in. */
function hear(el: HTMLElement): Told {
  const told: Told = { 'story-load': [], 'story-step': [], 'story-error': [] };
  for (const type of Object.keys(told) as (keyof Told)[])
    el.addEventListener(type, (e) => told[type].push((e as CustomEvent).detail));
  return told;
}
function put(attributes = '', inside = '<a href="/s">Open the story</a>') {
  const box = document.createElement('div');
  box.innerHTML = `<mvs-story ${attributes}>${inside}</mvs-story>`;
  const el = box.firstElementChild as MvsStoryElement;
  const told = hear(el);
  document.body.append(box);
  return { el, told };
}
const words = (el: Element) => el.shadowRoot!.querySelector('.stories-body')?.textContent ?? '';
const slot = (el: Element) => el.shadowRoot!.querySelector('slot');

describe('<mvs-story>', () => {
  it('shows the story of its src, tells it, and goes where step says', async () => {
    net = web({ [Address]: Two });
    const { el, told } = put(`src="${Address}"`);
    // what is inside stands until then
    expect(slot(el)).not.toBeNull();
    await until(() => told['story-step'].length > 0);
    expect(slot(el)).toBeNull();
    expect(words(el)).toContain('The first words.');
    expect(told['story-load']).toEqual([{ title: 'How it binds', count: 2 }]);
    expect(told['story-step']).toEqual([{ key: 'intro', title: 'Intro', index: 0, count: 2 }]);
    el.step = 'pocket';
    await until(() => told['story-step'].length > 1);
    expect(told['story-step'][1]).toEqual({ key: 'pocket', title: 'The pocket', index: 1, count: 2 });
    // the attribute is where it starts, and goes there again when it is set again
    el.setAttribute('step', 'intro');
    await until(() => told['story-step'].length > 2);
    expect(el.step).toBe('intro');
    expect(told['story-error']).toEqual([]);
  });

  it('from a disk, a page that has its files with it reads the story by the address in its table', async () => {
    vi.stubGlobal('molstarPacked', {});
    net = web({ 'https://packed.invalid/data/s.mvsj': Two });
    const base = document.createElement('base');
    base.href = 'file:///Users/me/page/index.html';
    document.head.append(base);
    try {
      const { told } = put('src="data/s.mvsj"');
      await until(() => told['story-step'].length > 0 || told['story-error'].length > 0);
      expect(told['story-error']).toEqual([]);
      expect(told['story-load']).toEqual([{ title: 'How it binds', count: 2 }]);
    } finally {
      base.remove();
    }
  });

  it('takes a story made in the page, as an object, set before the element is there too', async () => {
    // (an own property, as one set before the script has come leaves it)
    const el = document.createElement('mvs-story') as MvsStoryElement;
    Object.defineProperty(el, 'story', {
      value: JSON.parse(Two),
      configurable: true,
      enumerable: true,
      writable: true,
    });
    const told = hear(el);
    document.body.append(el);
    await until(() => told['story-step'].length > 0);
    expect(Object.hasOwn(el, 'story')).toBe(false);
    expect(told['story-load']).toEqual([{ title: 'How it binds', count: 2 }]);
  });

  it('the last story asked for is the one told', async () => {
    net = web({ [Address]: Two });
    const { el, told } = put(`src="${Address}"`);
    el.story = JSON.parse(story('Another', [{ key: 'a', title: 'A', description: 'Its words.' }]));
    await until(() => told['story-step'].length > 0);
    expect(told['story-load']).toEqual([{ title: 'Another', count: 1 }]);
    el.story = undefined;
    await until(() => told['story-load'].length > 1);
    expect(told['story-load'][1]).toMatchObject({ title: 'How it binds' });
  });

  it('moved it stays; taken out it lets go, and put back it is at its step, told once', async () => {
    net = web({ [Address]: Two });
    const { el, told } = put(`src="${Address}" step="pocket"`);
    await until(() => told['story-step'].length > 0);
    expect(told['story-step'][0].key).toBe('pocket');
    el.step = 'intro';
    await until(() => told['story-step'].length > 1);
    document.body.append(el);
    await new Promise((r) => setTimeout(r, 20));
    expect(plugins).toHaveLength(1);
    el.remove();
    await until(() => !el.shadowRoot!.querySelector('.stories-page'));
    document.body.append(el);
    await until(() => words(el).includes('The first words.') && !!el.shadowRoot!.querySelector('.stories-back'));
    expect(plugins).toHaveLength(2);
    expect(told['story-load']).toHaveLength(1);
    expect(told['story-step']).toHaveLength(2);
  });

  it('takes ← and → with the focus in it, which the page then does not hear, and no other key', async () => {
    const { el, told } = put();
    el.story = Two;
    await until(() => told['story-step'].length > 0);
    const heard: string[] = [];
    const page = (e: Event) => heard.push((e as KeyboardEvent).key);
    document.addEventListener('keydown', page);
    const text = el.shadowRoot!.querySelector('.stories-scroll [role="region"]')!;
    const press = (key: string, on: Element) =>
      on.dispatchEvent(new KeyboardEvent('keydown', { key, bubbles: true, cancelable: true, composed: true }));
    press('ArrowRight', document.body);
    press('ArrowRight', text);
    press(' ', text);
    press('PageDown', text);
    document.removeEventListener('keydown', page);
    await until(() => told['story-step'].length > 1);
    expect(heard).toEqual(['ArrowRight', ' ', 'PageDown']);
    expect(told['story-step']).toHaveLength(2);
  });

  it('says that a story is coming, a moment on, until its text or its failure is there', async () => {
    vi.spyOn(console, 'error').mockImplementation(() => {});
    const says = (el: Element) => el.shadowRoot!.querySelector('[role="status"].coming')!.textContent;
    let arrive = () => {};
    const line = new Promise<void>((r) => (arrive = r));
    const Slow = createMvsStoryClass({ draw: () => line.then(() => import('../mount-inline.js')), canvas });
    customElements.define('slow-story', Slow);
    const one = new Slow();
    const told = hear(one);
    one.story = Two;
    document.body.append(one);
    expect(says(one)).toBe('');
    await until(() => says(one) === 'Loading the story…');
    arrive();
    await until(() => told['story-step'].length > 0);
    expect(says(one)).toBe('');
    // the view does not say it a second time
    expect(one.shadowRoot!.querySelector('.stories-wait')).toBeNull();
    const none = new Slow();
    const failed = hear(none);
    none.setAttribute('src', Address);
    document.body.append(none);
    await until(() => failed['story-error'].length > 0);
    await new Promise((r) => setTimeout(r, 350));
    expect(says(none)).toBe('');
    // with nothing to tell it says nothing
    const empty = document.body.appendChild(new Slow());
    await new Promise((r) => setTimeout(r, 350));
    expect(says(empty)).toBe('');
  });

  it('View and Export go with tools="none", without another reading', async () => {
    const { el, told } = put();
    el.story = Two;
    await until(() => told['story-step'].length > 0);
    const tools = () => el.shadowRoot!.querySelectorAll('.stories-apart button').length;
    expect(tools()).toBe(2);
    el.setAttribute('tools', 'none');
    await until(() => tools() === 0);
    expect(plugins).toHaveLength(1);
  });

  it('a control under the pointer says what it does, the arrow which step is next', async () => {
    const { el, told } = put();
    el.story = Two;
    await until(() => told['story-step'].length > 0);
    let x = 0;
    const over = (name: string) => {
      const at = el.shadowRoot!.querySelector(`[aria-label^="${name}"]`)!;
      for (const type of ['pointerover', 'pointermove'])
        at.dispatchEvent(new PointerEvent(type, { bubbles: true, composed: true, clientX: ++x, clientY: 5 }));
    };
    const tip = () => el.shadowRoot!.querySelector<HTMLElement>('[role="tooltip"]:not([hidden])')?.textContent ?? '';
    over('Next');
    await until(() => tip().startsWith('Next: '));
    over('View');
    await until(() => tip() === 'View');
  });

  it('its theme is that of the text around it, or the one forced on a ground of its own', async () => {
    document.body.style.color = 'rgb(240, 240, 240)';
    const { el, told } = put();
    el.story = Two;
    await until(() => told['story-step'].length > 0);
    const page = el.shadowRoot!.querySelector<HTMLElement>('.stories-page')!;
    const host = page.parentElement!;
    expect(page.dataset.msuiTheme).toBe('dark');
    expect(host.dataset.apart).toBeUndefined();
    el.setAttribute('theme', 'light');
    expect(page.dataset.msuiTheme).toBe('light');
    // its ground is a rule where the theme is, not a value read above it (computed: `scripts/esbuild/_test/story-ground.test.mjs`)
    expect(host.dataset.apart).toBe('light');
    expect(host.style.getPropertyValue('--stories-ground')).toBe('');
    document.body.style.color = '';
  });
});

describe('the picture of its scene, for while it is far from the window', () => {
  it('goes with the tag', async () => {
    // near and far, each an observer of its own
    const observers: ((all: object[]) => void)[] = [];
    const seen = (isIntersecting: boolean) => {
      for (const hear of observers) hear([{ isIntersecting }]);
    };
    vi.stubGlobal(
      'IntersectionObserver',
      class {
        constructor(hear: (all: object[]) => void) {
          observers.push(hear);
        }
        observe() {}
        disconnect() {}
      },
    );
    const live = new Set<string>();
    let made = 0;
    vi.spyOn(URL, 'createObjectURL').mockImplementation(() => {
      live.add(`blob:${++made}`);
      return `blob:${made}`;
    });
    vi.spyOn(URL, 'revokeObjectURL').mockImplementation((url) => void live.delete(url));
    const { el, told } = put();
    el.story = Two;
    seen(true);
    await until(() => told['story-step'].length > 0);
    const plugin = plugins.at(-1)!;
    Object.defineProperty(plugin, 'canvas', { value: { value: { status: 'ready' } }, configurable: true });
    vi.spyOn(plugin.commands, 'run').mockResolvedValue({ ok: true, value: new Blob(['x']) } as never);
    seen(false);
    await until(() => !el.shadowRoot!.querySelector('.stories-page'));
    expect(live.size).toBe(1);
    el.remove();
    await until(() => live.size === 0);
  });
});

describe('the focus in it', () => {
  const Many = story('S', [
    { key: 'a', title: 'A', description: 'One. [On](#b)' },
    { key: 'b', title: 'B', description: 'Two.' },
  ]);
  const at = (el: Element) => el.shadowRoot!.activeElement;
  const button = (el: Element, name: RegExp) =>
    [...el.shadowRoot!.querySelectorAll<HTMLElement>('.stories-page :is(button, a)')].find((b) =>
      name.test(b.getAttribute('aria-label') ?? b.textContent ?? ''),
    )!;
  it('stays where one goes on as the step under it changes: a link to a step, the arrows', async () => {
    const { el, told } = put();
    el.story = Many;
    await until(() => told['story-step'].length > 0);
    const text = () => el.shadowRoot!.querySelector('.stories-scroll [role="region"]');
    const go = async (name: RegExp, n: number) => {
      button(el, name).focus();
      button(el, name).click();
      await until(() => told['story-step'].length === n);
      await new Promise((r) => setTimeout(r));
    };
    await go(/^On$/, 2);
    expect(at(el)).toBe(text());
    // an arrow that ends there is off, and keeps it
    await go(/^Previous/, 3);
    expect(at(el)).toBe(button(el, /^Previous/));
    expect(at(el)!.getAttribute('aria-disabled')).toBe('true');
    // no focus in the text: none is taken
    (at(el) as HTMLElement).blur();
    el.step = 'b';
    await until(() => told['story-step'].length === 4);
    expect(at(el)).toBeNull();
  });
});

describe('with nothing to show', () => {
  it('what is inside the tag is back, with why where the address is none', async () => {
    vi.spyOn(console, 'error').mockImplementation(() => {});
    const { el, told } = put('src="https://[bad"');
    const why = () => el.shadowRoot!.querySelector('[role="alert"]')?.textContent ?? '';
    await until(() => told['story-error'].length > 0);
    expect(slot(el)!.assignedElements()).toHaveLength(1);
    expect(why()).toBe('The story could not be opened. "https://[bad" is not an address.');
    el.story = Two;
    await until(() => told['story-step'].length > 0);
    expect([slot(el), why()]).toEqual([null, '']);
    el.removeAttribute('src');
    for (const nothing of [() => (el.story = undefined), () => el.setAttribute('src', 'https://[bad')]) {
      nothing();
      await until(() => !!slot(el));
      expect(el.shadowRoot!.querySelector('.stories-page')).toBeNull();
      expect(el.shadowRoot!.querySelector<HTMLElement>('.story')!.hidden).toBe(true);
    }
    await until(() => why() !== '');
    expect(why()).toContain('is not an address');
  });

  it('`hidden` hides it, over a `display` in the tag too', () => {
    const { el } = put('hidden style="display: block"');
    const text = [...(el.shadowRoot!.adoptedStyleSheets ?? [])]
      .flatMap((s) => [...s.cssRules].map((r) => r.cssText))
      .join();
    const own = el.shadowRoot!.querySelector('style')?.textContent ?? '';
    expect(text + own).toMatch(/:host\(\[hidden\]\)\s*\{\s*display:\s*none !important/);
  });
});

describe('what goes wrong with it', () => {
  it('a story that is not there: its whole address, once, what is inside back in its place', async () => {
    vi.spyOn(console, 'error').mockImplementation(() => {});
    const { el, told } = put(`src="${Address}"`);
    await until(() => told['story-error'].length > 0);
    expect(told['story-error']).toHaveLength(1);
    expect(told['story-error'][0]).toMatchObject({ code: 'story' });
    expect(told['story-error'][0].message).toContain(Address);
    expect(slot(el)).not.toBeNull();
    expect(told['story-load']).toEqual([]);
  });

  it('something missing from a step is told, the story too', async () => {
    vi.spyOn(console, 'error').mockImplementation(() => {});
    const { el, told } = put();
    el.story = story('S', [{ key: 'a', title: 'A', description: 'One', url: Gone }]);
    await until(() => told['story-error'].length > 0 && told['story-load'].length > 0);
    expect(told['story-error'][0]).toMatchObject({ code: 'scene' });
    expect(told['story-error'][0].message).toContain('gone.bcif');
  });

  it('a story written as an attribute is told as the mistake it is', async () => {
    vi.spyOn(console, 'error').mockImplementation(() => {});
    const { told } = put('story="[object Object]"');
    await until(() => told['story-error'].length > 0);
    expect(told['story-error'][0].message).toContain('element.story = story');
  });

  it('a tag that was not closed holds the rest of the page: said in the console', async () => {
    const said = vi.spyOn(console, 'error').mockImplementation(() => {});
    const { el, told } = put('', '<p>One</p><h2>Two</h2><p>Three</p><p>Four</p>');
    el.story = Two;
    await until(() => told['story-step'].length > 0);
    expect(said.mock.calls.map((c) => String(c[0])).join()).toContain('Close it: <mvs-story …></mvs-story>');
  });

  it('defined twice, the first stays', () => {
    expect(defineMvsStory()).toBe(false);
  });
});
