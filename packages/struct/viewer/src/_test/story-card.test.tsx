/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type ReadonlyState, State } from '@molstar/core/reactive';
import type { StructPlugin } from '@molstar/struct-plugin';
import {
  Markdown,
  type MarkdownImage,
  type MarkdownLinkHandler,
  type MarkdownLinkState,
} from '@molstar/ui/components/markdown/markdown';
import { createRoot, flush } from '@molstar/ui/dom';
import { viewOpen } from '@molstar/ui/shell/layout';
import { afterAll, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { createMarkdownHost, type MarkdownHostOptions } from '../markdown.js';
import { ReadTurn } from '../markdown-pictures.js';
import { loadStoryCard, tellsAStory } from '../views/story/story-card-view.js';
import type { StructViewer } from '../viewer.js';
import { defaultPlugin, load1cbs, microtasks, mountViewer } from './fixture.js';

// The Story card and the Markdown host (viewer › Story, Markdown): a link read by the plugin's link table runs its
// commands as `link`; `#key` steps, one to no step inert; blocked and unknown links muted with their reasons; the
// preview's host runs nothing; the card titled by the step (a heading that repeats it titles it "Story"), the playback
// bar its step row. EC-58 (opened on its own after a story's load) is `story-open.test.ts`'s, in Node.

let plugin: StructPlugin;
/** The loaded structure's node: a ref that resolves. */
let node: string;
let viewer: StructViewer;
let el: HTMLElement;
let close: () => Promise<void>;
// The kept layout's debounced write (`settings.set`, 150 ms of real time) would land in `ran` whenever the machine is
// slow enough for it to fall inside a test: the viewer's layout timer never fires here (no write is this file's).
const idleTimers = { setTimeout: () => 0, clearTimeout: () => {} };
const ran: { id: string; origin: string; args: object }[] = [];
beforeAll(async () => {
  plugin = await defaultPlugin();
  ({ viewer, el, close } = await mountViewer(plugin, undefined, { timers: idleTimers }));
  await load1cbs(plugin);
  node = plugin.models.scene.current.value[0];
  plugin.on('command', (e) => {
    ran.push({ id: e.id, origin: String((e as { origin?: string }).origin ?? ''), args: e.args as object });
  });
});
afterAll(async () => {
  await close();
  await plugin.dispose();
});

const settle = async () => {
  await plugin.settle();
  await microtasks();
  flush();
};
const card = () => el.querySelector<HTMLElement>('[data-story-card]');
const heading = () => el.querySelector<HTMLElement>('[data-story-heading]')?.textContent;

// the later tests read the snapshots the first one added: in file order whatever the shuffle
describe('the Markdown host (viewer › Markdown)', { shuffle: false }, () => {
  it('reads each link by the link table: steps, inert and blocked ones with their reasons, commands as `link`', async () => {
    await plugin.commands.run('snapshot.add', { title: 'Site' });
    const host = createMarkdownHost(plugin);
    const step = host.link!('#site') as MarkdownLinkHandler;
    expect(typeof step).toBe('function');
    expect(host.link!('#nowhere')).toEqual({ state: 'inert', reason: 'No snapshot "nowhere"' });
    const blocked = host.link!('!cmd=scene.remove') as MarkdownLinkState;
    expect(blocked.state).toBe('blocked');
    expect(blocked.reason).toContain('scene.remove');
    expect((host.link!('!frobnicate=1') as MarkdownLinkState).state).toBe('blocked');
    expect(host.link!('https://molstar.org')).toBeUndefined();
    // a highlight: enter and leave run, nothing on a click (a tap shows it: `hoverOnly`)
    const hover = host.link!(`!highlight-refs=${node}`) as MarkdownLinkHandler;
    expect(hover.hoverOnly).toBe(true);
    ran.length = 0;
    hover('enter');
    hover('leave');
    step('click');
    await settle();
    expect(ran.map((r) => [r.id, r.origin])).toEqual([
      ['highlight.set', 'link'],
      ['highlight.clear', 'link'],
      ['snapshot.apply', 'link'],
    ]);
    // the preview's: drawn, run nothing
    const inert = createMarkdownHost(plugin, { inert: true });
    ran.length = 0;
    (inert.link!('#site') as MarkdownLinkHandler)('click');
    (inert.link!(`!highlight-refs=${node}`) as MarkdownLinkHandler)('enter');
    await settle();
    expect(ran).toEqual([]);
    expect(inert.link!('#nowhere')).toEqual({ state: 'inert', reason: 'No snapshot "nowhere"' });
  });

  it('refs that resolve to nothing leave the link inert and muted; some resolving is enough (EC-362)', async () => {
    const host = createMarkdownHost(plugin);
    expect(host.link!('!focus-refs=lig')).toEqual({ state: 'inert', reason: 'Nothing named `lig` in this scene' });
    expect(host.link!('!highlight-refs=lig,other')).toEqual({
      state: 'inert',
      reason: 'Nothing named `lig`, `other` in this scene',
    });
    // one of two there: the link acts on that one
    const some = host.link!(`!focus-refs=lig,${node}`) as MarkdownLinkHandler;
    expect(typeof some).toBe('function');
    ran.length = 0;
    some('click');
    await settle();
    expect(ran.map((r) => [r.id, r.args])).toEqual([
      ['focus.set', { target: { select: { combine: 'union', of: [{ node }] } } }],
    ]);
    // the rest of the table is as it was: a query names no ref
    expect(typeof host.link!('!query=resn%20HEM&lang=pymol&action=highlight')).toBe('function');
    const el = Markdown({ source: '[a](!focus-refs=lig) and [b](#site)', host });
    expect(el.querySelector('[data-link-state="inert"]')?.textContent).toBe('a');
  });

  it('a step asked for: its links are not judged by the scene of the one before', async () => {
    const { snapshots } = plugin.models;
    const asked = new State<string | undefined>('site');
    const own = Object.getOwnPropertyDescriptor(snapshots, 'asked')!;
    Object.defineProperty(snapshots, 'asked', { ...own, value: asked.asReadonly });
    try {
      const host = createMarkdownHost(plugin);
      const there = host.link!(`!highlight-refs=${node}`) as ReadonlyState<MarkdownLinkHandler>;
      const gone = host.link!('!highlight-refs=lig') as ReadonlyState<MarkdownLinkHandler | MarkdownLinkState>;
      const run = there.value;
      expect([typeof run, typeof gone.value]).toEqual(['function', 'function']);
      const seen: unknown[] = [];
      const subs = [there.subscribe(() => {}), gone.subscribe((v) => seen.push(v))];
      // nothing to run yet
      ran.length = 0;
      (gone.value as MarkdownLinkHandler)('enter');
      await settle();
      expect(ran).toEqual([]);
      asked.set(undefined);
      expect(there.value).toBe(run);
      expect(gone.value).toEqual({ state: 'inert', reason: 'Nothing named `lig` in this scene' });
      for (const s of subs) s.unsubscribe();
    } finally {
      Object.defineProperty(snapshots, 'asked', own);
    }
  });

  describe('pictures', () => {
    const revoked: string[] = [];
    const asked: [string, unknown][] = [];
    /** Reads that wait for `release`. */
    let gate: Promise<void> | undefined;
    const sizeOf = (src: string) => Number(/(\d+)px/.exec(src)?.[1] ?? 1);
    beforeAll(() => {
      const { snapshots } = plugin.models;
      vi.spyOn(snapshots, 'hasPicture').mockImplementation((src) => src === 'fig.png');
      vi.spyOn(snapshots, 'picture').mockImplementation(async (src, o) => {
        asked.push([src, o?.held]);
        await gate;
        if (src === 'refused.png') throw new Error('Not allowed');
        const type = src.endsWith('.svg') ? 'image/svg+xml' : 'image/png';
        return { blob: new Blob([src], { type }), pixels: sizeOf(src) };
      });
    });
    beforeEach(() => {
      asked.length = revoked.length = 0;
      gate = undefined;
      let n = 0;
      vi.spyOn(URL, 'createObjectURL').mockImplementation(() => `blob:${n++}`);
      vi.spyOn(URL, 'revokeObjectURL').mockImplementation((u) => void revoked.push(u));
    });
    afterAll(() => void vi.restoreAllMocks());
    const read = (x: unknown) => (x as MarkdownImage).read(new AbortController().signal);
    /** A host as a page has it, and its texts, each drawn and gone in a scope of its own. */
    const page = () => {
      let end = () => {};
      const host = createRoot((dispose) => {
        end = dispose;
        return createMarkdownHost(plugin, { images: 'policy' });
      });
      const text = (...srcs: string[]) =>
        createRoot((dispose) => ({ images: srcs.map((s) => host.image!(s, '')), end: dispose }));
      return { host, text, end: () => end() };
    };

    it('an archive’s always, one on the web only with `images: policy`, read once as it is asked for', async () => {
      const plain = createMarkdownHost(plugin);
      expect(plain.image!('https://a.org/p.png', '')).toBeUndefined();
      const fig = plain.image!('fig.png', '');
      expect(asked).toEqual([]);
      expect(await read(fig)).toBe('blob:0');
      const { text, end } = page();
      asked.length = 0;
      const one = text('https://a.org/p.png', 'https://a.org/p.png', 'refused.png');
      expect(asked).toEqual([]);
      expect(await read(one.images[0])).toBe('blob:1');
      expect(await read(one.images[1])).toBe('blob:1');
      await expect(read(one.images[2])).rejects.toThrow('Not allowed');
      expect(asked).toEqual([
        ['https://a.org/p.png', false],
        ['refused.png', false],
      ]);
      one.end();
      end();
    });

    it('a drawing has an address without an origin: its script runs nowhere as the page', async () => {
      const { text, end } = page();
      const one = text('a.svg');
      expect(await read(one.images[0])).toMatch(/^data:image\/svg\+xml;base64,/);
      one.end();
      end();
    });

    it('go with their text, not the page: the next step’s are read anew', async () => {
      const { text, end } = page();
      const one = text('a.png');
      await read(one.images[0]);
      expect(revoked).toEqual([]);
      one.end();
      expect(revoked).toEqual(['blob:0']);
      const two = text('a.png');
      expect(await read(two.images[0])).toBe('blob:1');
      two.end();
      end();
      expect(revoked).toEqual(['blob:0', 'blob:1']);
    });

    it('a few are read at once, no more shown than the bounds of a text and of the page', async () => {
      let release = () => {};
      gate = new Promise((r) => (release = r));
      const { text, end } = page();
      const bound = plugin.config.markdown.images;
      const many = text(...Array.from({ length: 300 }, (_, i) => `${i}.png`));
      const all = Promise.allSettled(many.images.map(read));
      await microtasks();
      expect(asked.length).toBe(4);
      release();
      const results = await all;
      const shown = results.filter((r) => r.status === 'fulfilled').length;
      expect(shown).toBe(bound.perText.count);
      expect(asked.length).toBeLessThanOrEqual(shown + 4);
      const last = results.at(-1) as PromiseRejectedResult;
      expect(last.reason.message).toBe('More pictures than this viewer shows at once');
      // by their pixels, and over the texts together
      const big = `${bound.perText.pixels * 0.9}px.png`;
      const others = [text(big, `2${big}`), text(big), text(big)];
      expect(await read(others[0].images[0])).toMatch(/^blob:/);
      await expect(read(others[0].images[1])).rejects.toThrow('More pictures');
      expect(await read(others[1].images[0])).toMatch(/^blob:/);
      await expect(read(others[2].images[0])).rejects.toThrow('More pictures');
      many.end();
      for (const t of others) t.end();
      // all let go of: the page has room again
      const after = text(big);
      expect(await read(after.images[0])).toMatch(/^blob:/);
      after.end();
      end();
    });

    it('some that never answer hold the others up a short while only', async () => {
      const { snapshots } = plugin.models;
      gate = undefined;
      const answer = vi.mocked(snapshots.picture).getMockImplementation()!;
      vi.mocked(snapshots.picture).mockImplementation((src, o) =>
        src.startsWith('never') ? new Promise(() => {}) : answer(src, o),
      );
      vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
      const { text, end } = page();
      const one = text('never1.png', 'never2.png', 'never3.png', 'never4.png', 'never5.png', 'a.png', 'b.png');
      for (const i of one.images.slice(0, 5)) void read(i).catch(() => {});
      const [a, b] = one.images.slice(5).map(read);
      await vi.advanceTimersByTimeAsync(ReadTurn - 1);
      expect(URL.createObjectURL).not.toHaveBeenCalled();
      await vi.advanceTimersByTimeAsync(1);
      expect(await Promise.all([a, b])).toEqual([expect.stringMatching(/^blob:/), expect.stringMatching(/^blob:/)]);
      vi.useRealTimers();
      vi.mocked(snapshots.picture).mockImplementation(answer);
      one.end();
      end();
    });

    it('a text gone while its picture is read shows nothing and holds nothing', async () => {
      let release = () => {};
      gate = new Promise((r) => (release = r));
      const { text, end } = page();
      const one = text('a.png');
      const reading = read(one.images[0]);
      await microtasks();
      one.end();
      release();
      await expect(reading).rejects.toThrow();
      expect(URL.createObjectURL).not.toHaveBeenCalled();
      end();
    });
  });

  it('a malformed escape in a `#key` is the key as written: inert, the render goes on', () => {
    const host = createMarkdownHost(plugin);
    expect(host.link!('#100%')).toEqual({ state: 'inert', reason: 'No snapshot "100%"' });
    expect(host.link!('#%E0%A4')).toEqual({ state: 'inert', reason: 'No snapshot "%E0%A4"' });
    const el = Markdown({ source: '[a](#100%) and [b](#site)', host });
    expect(el.querySelector('[data-link-state="inert"]')?.textContent).toBe('a');
    expect(el.querySelector('a')?.textContent).toBe('b');
  });

  it('draws the inline renderers: a swatch, a palette; an engine renderer it does not draw is its alt text', () => {
    const host = createMarkdownHost(plugin);
    const swatch = host.image!('!color-swatch=%23e66', 'red') as HTMLElement;
    expect(swatch.dataset.mdSwatch).toBe('');
    expect(swatch.style.getPropertyValue('--md-swatch')).toBe('#e66');
    const bar = host.image!('!color-palette-colors=red,blue&color-palette-discrete', '') as HTMLElement;
    expect(bar.style.getPropertyValue('--md-palette')).toContain('red 0% 50%');
    expect((host.image!('!sparkline=1,2', 'a sparkline') as Node).textContent).toBe('a sparkline');
    expect(host.image!('a.png', '')).toBeUndefined();
  });
});

// each test builds on the story the ones before it loaded: in file order whatever the shuffle
describe('the Story card (viewer › Story)', { shuffle: false }, () => {
  it('with no story it says so, with a way to the list (EC-180)', async () => {
    await plugin.commands.run('snapshot.clear', { confirm: true });
    await loadStoryCard();
    await viewer.run('view.open', { view: 'core.card.story' });
    await microtasks();
    await loadStoryCard();
    flush();
    expect(card()?.textContent).toContain('There is no story. Add snapshots to tell one.');
    expect(heading()).toBe('Story');
    await viewer.run('view.close', { pane: 'core.card.story' });
    flush();
  });

  it('titled by the current step; opened from the Snapshots tab or `view.open`', async () => {
    await plugin.commands.run('snapshot.clear', { confirm: true });
    await plugin.commands.run('snapshot.add', {
      title: 'Overview',
      description: `The [pocket](!highlight-refs=${node}), [next](#ligand), [nowhere](#nowhere), [remove](!cmd=scene.remove).`,
    });
    await plugin.commands.run('snapshot.add', { title: 'Ligand', description: '# Ligand\n\nBound in the pocket.' });
    await plugin.commands.run('snapshot.apply', { key: 'overview' });
    await viewer.run('view.open', { view: 'core.card.story' });
    await settle();
    await loadStoryCard();
    flush();
    expect(viewOpen(viewer.shell.layout.value, 'core.card.story')).toBe(true);
    expect(heading()).toBe('Overview');
  });

  it('the description with its links: a step link, an inert one and a blocked one muted with their reasons', () => {
    const text = card()!;
    const links = [...text.querySelectorAll<HTMLElement>('a, [data-link-state]')];
    expect(links.map((l) => [l.textContent, l.dataset.linkState ?? 'link'])).toEqual([
      ['pocket', 'link'],
      ['next', 'link'],
      ['nowhere', 'inert'],
      ['remove', 'blocked'],
    ]);
    expect(links[2].dataset.tip).toBe('No snapshot "nowhere"');
    expect(links[3].dataset.tip).toContain('scene.remove');
  });

  it('the playback bar is its step row (auto); a step link applies; a heading that repeats the title titles it "Story"', async () => {
    expect(card()!.querySelector('[data-step-row] [role="group"]')).not.toBeNull();
    // the stage's corner has no bar while the card holds it
    const next = [...card()!.querySelectorAll<HTMLAnchorElement>('a')].find((a) => a.textContent === 'next')!;
    next.click();
    await settle();
    expect(plugin.models.snapshots.current.value).toBe('ligand');
    expect(heading()).toBe('Story');
    expect(card()!.querySelector('h3')?.textContent).toBe('Ligand');
  });

  it("the narration's bar: its icon drawn, by how the player is, never its name as text", async () => {
    const audio = plugin.models.audio as unknown as { set(p: object): void };
    try {
      for (const state of ['playing', 'failed'] as const) {
        audio.set({ src: 'https://example.org/tour.mp3', state });
        await settle();
        const slot = el.querySelector('[data-story-audio] .msui-slot')!;
        expect([slot.textContent, slot.querySelectorAll('svg').length]).toEqual(['', 1]);
      }
    } finally {
      audio.set({ src: undefined, state: 'idle' });
    }
  });

  it('a step with no description says so, with a way to Snapshots; a described one shows its description', async () => {
    expect(card()!.textContent).not.toContain('This snapshot has no description.');
    await plugin.commands.run('snapshot.add', { title: 'Plain' });
    await plugin.commands.run('snapshot.apply', { key: 'plain' });
    await settle();
    flush();
    expect(card()!.textContent).toContain('This snapshot has no description. Write one in Snapshots.');
    await plugin.commands.run('snapshot.apply', { key: 'ligand' });
    await settle();
    flush();
    expect(card()!.textContent).toContain('Bound in the pocket.');
    expect(card()!.textContent).not.toContain('This snapshot has no description.');
  });

  it('tells a story with two steps or one described', () => {
    expect(tellsAStory([{ description: '' }])).toBe(false);
    expect(tellsAStory([{ description: 'x' }])).toBe(true);
    expect(tellsAStory([{ description: '' }, { description: '' }])).toBe(true);
  });
});
