/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `<mvs-story>`: a story in a page, by one tag. This module is all a page starts with: it knows when to draw, not how
// (`mount-inline.tsx`, loaded as a story first comes near the window). A canvas is held only near it: a browser keeps
// few and takes the oldest away without asking. Importing this needs no DOM; `index.ts` defines the element.

import { State } from '@molstar/core/reactive';
import { PLUGIN_VERSION } from '@molstar/engine/version';
import { PackedBase, pagePackedFiles } from '@molstar/struct-plugin/packed-base';
import type { InlineOptions, mountInline } from './mount-inline.js';
import type { StoryReader, StorySource } from './reader.js';

export const MvsStoryTag = 'mvs-story';

/** What `<mvs-story>` tells; none bubbles. */
export interface MvsStoryEventMap {
  /** The story is there, its first scene drawn. */
  'story-load': CustomEvent<{ readonly title?: string; readonly count: number }>;
  /** A step is shown, the first one too. */
  'story-step': CustomEvent<{
    readonly key: string;
    readonly title: string;
    readonly index: number;
    readonly count: number;
  }>;
  /** `story`: none is shown; `scene`: something of a step is missing; `canvas`: no picture, the text is told. */
  'story-error': CustomEvent<{ readonly code: 'story' | 'scene' | 'canvas'; readonly message: string }>;
}

/** Its events as React 19 takes them in a tag (`onstory-step={(e) => …}`). */
export type MvsStoryHandlers = {
  [K in keyof MvsStoryEventMap as `on${K}`]?: (event: MvsStoryEventMap[K]) => void;
};

/** What may be written in the tag. */
export interface MvsStoryAttributes {
  /** The story's address: a MolViewSpec document (`.mvsj`, `.mvsx`), or a session with steps (`.molsx`, `.molsj`). */
  src?: string;
  /** The key of the step it starts at; set later: goes there. */
  step?: string;
  /** Default: light or dark by the color of the text around it. */
  theme?: 'light' | 'dark';
  /** `none`: without View and Export. */
  tools?: 'none';
}

type Listener<K extends keyof MvsStoryEventMap> = (this: MvsStoryElement, event: MvsStoryEventMap[K]) => unknown;

export interface MvsStoryElement extends HTMLElement {
  /** A story made in the page, in place of `src`: a MolViewSpec document as an object or its text, or an `.mvsx`'s bytes. */
  story: object | string | Uint8Array | ArrayBuffer | undefined;
  /** The key of the step shown; set: goes there. */
  step: string | undefined;
  addEventListener<K extends keyof MvsStoryEventMap>(
    type: K,
    listener: Listener<K>,
    options?: boolean | AddEventListenerOptions,
  ): void;
  addEventListener(
    type: string,
    listener: EventListenerOrEventListenerObject,
    options?: boolean | AddEventListenerOptions,
  ): void;
  removeEventListener<K extends keyof MvsStoryEventMap>(
    type: K,
    listener: Listener<K>,
    options?: boolean | EventListenerOptions,
  ): void;
  removeEventListener(
    type: string,
    listener: EventListenerOrEventListenerObject,
    options?: boolean | EventListenerOptions,
  ): void;
}

declare global {
  interface HTMLElementTagNameMap {
    'mvs-story': MvsStoryElement;
  }
}

export interface MvsStoryOptions {
  /** How a story is drawn; default the package's, loaded when first asked for. A test gives its own. */
  readonly draw?: () => Promise<{ readonly mountInline: typeof mountInline }>;
  readonly canvas?: InlineOptions['canvas'];
}

/** Drawn within a screen of the window; let go of when over two away. */
const Near = '100%';
const Far = '200%';
/** How long a story may take before the box says that it is coming (ms): words that flash say nothing. */
const Quick = 300;
/** Under this width the text is under the scene, and both want more height. */
const Tall = 760;

const sheetOf = (isTall: boolean) =>
  `:host { display: block; position: relative; height: ${isTall ? 640 : 480}px; }
:host([hidden]) { display: none !important; }
/* (not a height of 100%: of a box that the page stretches, by flex: 1 or a min-height, that is none) */
.story { position: absolute; inset: 0; }
.story[hidden] { display: none; }
.coming { position: absolute; inset: 0; display: grid; place-content: center; opacity: 0.7; pointer-events: none; }
.why { margin-top: 0.5em; }
.why:empty { display: none; }
.story[data-apart='dark'] ~ .coming { color: #e6e6e6; }
.story[data-apart='light'] ~ .coming { color: #222; }
@media (prefers-reduced-motion: no-preference) {
  .coming { animation: coming 1.2s ease-in-out infinite alternate; }
}
@keyframes coming { to { opacity: 0.4; } }
:host(:fullscreen) .stories-page { background: var(--msui-bg); }
.story[data-accent] :is(.stories-page, [data-msui-theme]) { --msui-accent: var(--mvs-story-accent); }`;

type Drawn = { readonly end: () => void; readonly reader: () => StoryReader | undefined };

/** The class, made when called: this module is imported where there is no DOM too. */
export function createMvsStoryClass(options: MvsStoryOptions = {}): new () => MvsStoryElement {
  const draw = options.draw ?? (() => import('./mount-inline.js'));

  return class MvsStory extends HTMLElement implements MvsStoryElement {
    static readonly observedAttributes = ['src', 'step', 'theme', 'tools', 'story'];

    readonly #host: HTMLElement;
    readonly #inside: HTMLSlotElement;
    /** Says that a story is coming: in the page from the start, so a screen reader hears its words come. */
    readonly #coming: HTMLElement;
    /** Why nothing is shown, under what is inside the tag. */
    readonly #why: HTMLElement;
    readonly #sheet: (isTall: boolean) => void;
    readonly #theme = new State<'light' | 'dark' | undefined>(undefined);
    readonly #tools = new State(true);
    /** The step asked for, then the one shown: kept while the story is let go of. */
    readonly #step = new State<string | undefined>(undefined);
    #story: MvsStoryElement['story'];
    #drawn: Drawn | undefined;
    /** Which story it is: one drawn for an older one goes. */
    #generation = 0;
    #drawnFor = -1;
    #isNear = false;
    #poster: string | undefined;
    #isAsked = false;
    #queue: Promise<void> = Promise.resolve();
    #watching: (() => void) | undefined;
    #isTold = false;

    constructor() {
      super();
      const root = this.attachShadow({ mode: 'open' });
      this.#sheet = ownSheet(root);
      this.#sheet(false);
      this.#host = document.createElement('div');
      this.#host.className = 'story';
      this.#host.hidden = true;
      // what is inside the tag stands until the story does
      this.#inside = document.createElement('slot');
      this.#coming = document.createElement('div');
      this.#coming.className = 'coming';
      this.#coming.setAttribute('role', 'status');
      this.#why = document.createElement('div');
      this.#why.className = 'why';
      this.#why.setAttribute('role', 'alert');
      root.append(this.#host, this.#inside, this.#why, this.#coming);
    }

    get story() {
      return this.#story;
    }
    set story(story) {
      this.#story = story ?? undefined;
      this.#renew();
    }

    get step() {
      return this.#step.value;
    }
    set step(key: string | undefined) {
      this.#step.set(key ?? undefined);
    }

    connectedCallback() {
      // set before the class was there: an own property, which hides the class's
      for (const name of ['story', 'step'] as const) {
        if (!Object.hasOwn(this, name)) continue;
        const value = this[name];
        delete (this as Partial<MvsStoryElement>)[name];
        this[name] = value as never;
      }
      this.#watching ??= this.#watch();
      this.#sync();
    }

    disconnectedCallback() {
      // (one moved in the page is out and in within a task)
      queueMicrotask(() => {
        if (this.isConnected) return;
        this.#watching?.();
        this.#watching = undefined;
        this.#isNear = false;
        this.#sync();
      });
    }

    attributeChangedCallback(name: string, old: string | null, value: string | null) {
      if (name === 'theme') this.#theme.set(value === 'light' || value === 'dark' ? value : undefined);
      else if (name === 'tools') this.#tools.set(value !== 'none');
      else if (name === 'step') this.#step.set(value ?? undefined);
      else if (old !== value) {
        this.#renew();
      }
    }

    #renew() {
      // another story after one that was drawn starts as its attribute says
      if (this.#drawnFor === this.#generation) this.#step.set(this.getAttribute('step') ?? undefined);
      this.#generation++;
      this.#setPoster(undefined);
      this.#sync();
    }

    /** The story asked for; a string: why there is none. */
    #source(): { readonly source: StorySource; readonly folders: readonly string[] } | string | undefined {
      const story = this.#story;
      if (story !== undefined) {
        if (typeof story === 'string') return { source: { data: story }, folders: [] };
        if (story instanceof Uint8Array) return { source: { data: story }, folders: [] };
        if (story instanceof ArrayBuffer) return { source: { data: new Uint8Array(story) }, folders: [] };
        return { source: { data: JSON.stringify(story) }, folders: [] };
      }
      const written = this.getAttribute('story');
      if (written !== null)
        return `The story was written as an attribute, "${written.slice(0, 40)}": a story made in the page is set as a property, element.story = story.`;
      const src = this.getAttribute('src')?.trim();
      if (!src) return undefined;
      try {
        const { baseURI } = this.ownerDocument;
        // (a page from a disk that has its files with it: a folder stands for its own)
        const isPacked = !/^https?:/.test(baseURI) && !!pagePackedFiles();
        const { href } = new URL(src, isPacked ? PackedBase : baseURI);
        return { source: { url: href }, folders: /^https?:/.test(href) ? [href] : [] };
      } catch {
        return `"${src}" is not an address.`;
      }
    }

    /** What is drawn brought in line with what is asked for, once for the changes of a task. */
    #sync() {
      if (this.#isAsked) return;
      this.#isAsked = true;
      queueMicrotask(() => {
        this.#isAsked = false;
        this.#queue = this.#queue.then(() => this.#bring()).catch((e) => this.#fail('story', wordsOf(e)));
      });
    }

    async #bring() {
      const isWanted = this.isConnected && this.#isNear;
      if (this.#drawn && (!isWanted || this.#drawnFor !== this.#generation)) {
        const generation = this.#generation;
        if (this.isConnected && this.#drawnFor === generation) {
          await this.#keepPicture(this.#drawn);
          // back in the meantime
          if (this.isConnected && this.#isNear && generation === this.#generation) return;
          // another story was asked for as it was made: not its picture
          if (generation !== this.#generation) this.#setPoster(undefined);
        }
        this.#drawn.end();
        this.#drawn = undefined;
        this.#host.replaceChildren();
      }
      if (this.#drawn) return;
      // (its last picture is for one that comes back near)
      if (!this.isConnected) this.#setPoster(undefined);
      if (!this.isConnected || !this.#isNear) return this.#waits(false);
      const from = this.#source();
      this.#waits(from !== undefined);
      if (from === undefined) return this.#showInside();
      const generation = this.#generation;
      this.#drawnFor = generation;
      if (typeof from === 'string') return this.#fail('story', from);
      const { mountInline } = await draw();
      if (generation !== this.#generation || !this.isConnected || !this.#isNear) return this.#sync();
      this.#warnOfSwallowed();
      this.#host.hidden = false;
      this.#inside.remove();
      this.#why.textContent = '';
      let reader: StoryReader | undefined;
      const offs: { unsubscribe(): void }[] = [];
      const stop = mountInline(this, this.#host, {
        source: from.source,
        step: { named: this.#step.asReadonly, show: (key) => this.#step.set(key) },
        theme: this.#theme,
        tools: this.#tools,
        inline: {
          folders: from.folders,
          ...(this.ownerDocument.fullscreenEnabled ? { fullScreen: () => this.#fullScreen() } : {}),
          ...(this.#poster ? { poster: this.#poster } : {}),
          waits: (is) => this.#waits(is),
        },
        onReader: (r) => {
          reader = r;
          this.#tell(r, offs);
        },
        ...(options.canvas ? { canvas: options.canvas } : {}),
      });
      this.#drawn = {
        reader: () => reader,
        end: () => {
          for (const s of offs.splice(0)) s.unsubscribe();
          stop();
          this.#waits(false);
        },
      };
    }

    /** The tag's own content again, with why there is no story. */
    #showInside(why = '') {
      this.#host.hidden = true;
      if (!this.#inside.isConnected) this.#host.after(this.#inside);
      this.#why.textContent = why;
    }

    #timer: ReturnType<typeof setTimeout> | undefined;
    /** While nothing of the story is there, a moment on, the box says so; one coming back has its last picture. */
    #waits(is: boolean) {
      if (is && this.#timer !== undefined) return;
      clearTimeout(this.#timer);
      this.#timer = undefined;
      this.#coming.textContent = '';
      if (is && !this.#poster) this.#timer = setTimeout(() => (this.#coming.textContent = 'Loading the story…'), Quick);
    }

    #tell(reader: StoryReader, offs: { unsubscribe(): void }[]) {
      // one coming back after it was let go of has told all this
      const isBack = this.#isTold && this.#drawnFor === this.#toldFor;
      this.#isTold = true;
      this.#toldFor = this.#drawnFor;
      let isLoaded = isBack;
      let last = isBack ? this.#lastStep : undefined;
      const step = () => {
        const told = reader.told.value;
        const at = told?.steps[told.index];
        if (!told || !at || told.isComing || !isLoaded || at.key === last) return;
        last = this.#lastStep = at.key;
        this.#step.set(at.key);
        this.#event('story-step', { key: at.key, title: at.title, index: told.index, count: told.steps.length });
      };
      offs.push(
        reader.opening.subscribe((o) => {
          if (o.kind === 'failed') return this.#fail('story', o.why);
          if (o.kind !== 'open') return;
          const told = reader.told.value;
          const count = told?.steps.length ?? 0;
          if (!isLoaded) {
            isLoaded = true;
            this.#event('story-load', { ...(told?.title ? { title: told.title } : {}), count });
          }
          const asked = this.getAttribute('step');
          if (!isBack && asked && told && !told.steps.some((s) => s.key === asked))
            console.warn(
              `<${this.localName}> has no step "${asked}". Its steps: ${told.steps.map((s) => s.key).join(', ')}`,
            );
          step();
        }),
        reader.told.subscribe(step),
        reader.trouble.subscribe((why) => why && this.#fail('scene', why)),
        reader.plugin.canvas.subscribe((c) => {
          if (c.status === 'failed') this.#fail('canvas', c.error?.message ?? 'There is no picture.');
        }),
      );
    }
    #toldFor = -1;
    #lastStep: string | undefined;

    #event<K extends keyof MvsStoryEventMap>(type: K, detail: MvsStoryEventMap[K]['detail']) {
      this.dispatchEvent(new CustomEvent(type, { detail }));
    }

    readonly #failed = new Set<string>();
    #fail(code: MvsStoryEventMap['story-error']['detail']['code'], message: string) {
      if (code === 'story') {
        this.#waits(false);
        // (one that is drawn says it itself)
        if (!this.#drawn) this.#showInside(`The story could not be opened. ${message}`);
      }
      const key = `${this.#generation} ${code} ${message}`;
      if (this.#failed.has(key)) return;
      this.#failed.add(key);
      console.error(`<${this.localName}> ${message}`, this);
      this.#event('story-error', { code, message });
    }

    #fullScreen() {
      if (this.ownerDocument.fullscreenElement === this) void this.ownerDocument.exitFullscreen();
      else void this.requestFullscreen().catch(() => {});
    }

    /** The scene as it is, for while it is not there. */
    async #keepPicture(drawn: Drawn) {
      const plugin = drawn.reader()?.plugin;
      if (plugin?.canvas.value.status !== 'ready') return;
      const image = await plugin.commands.run(
        'export.image',
        { size: 'viewport', format: 'webp' },
        { origin: 'host', quiet: true },
      );
      if (image.ok && image.value instanceof Blob) this.#setPoster(URL.createObjectURL(image.value));
    }

    #setPoster(url: string | undefined) {
      if (this.#poster) URL.revokeObjectURL(this.#poster);
      this.#poster = url;
    }

    /** `<mvs-story src="…" />`: HTML has no such tag, and the page after it is inside. */
    #warnOfSwallowed() {
      if (!this.querySelector(this.localName) && this.childElementCount <= 3 && (this.textContent?.length ?? 0) < 600)
        return;
      console.error(
        `<${this.localName}> holds ${this.childElementCount} elements of the page, which are gone once the story shows. Close it: <${this.localName} …></${this.localName}>, not <${this.localName} … />.`,
        this,
      );
    }

    /** Its place in the page and its width, while it is in it. */
    #watch(): () => void {
      const ends: (() => void)[] = [];
      const near = (is: boolean) => {
        if (this.#isNear === is) return;
        this.#isNear = is;
        this.#sync();
      };
      if (typeof IntersectionObserver === 'undefined') near(true);
      else {
        const observe = (rootMargin: string, told: (isIn: boolean) => void) => {
          const o = new IntersectionObserver((all) => told(all[all.length - 1].isIntersecting), { rootMargin });
          o.observe(this);
          ends.push(() => o.disconnect());
        };
        observe(Near, (isIn) => isIn && near(true));
        observe(Far, (isIn) => !isIn && near(false));
      }
      if (typeof ResizeObserver !== 'undefined') {
        let wasTall = false;
        const o = new ResizeObserver(() => {
          const isTall = this.clientWidth > 0 && this.clientWidth < Tall;
          if (isTall !== wasTall) this.#sheet((wasTall = isTall));
        });
        o.observe(this);
        ends.push(() => o.disconnect());
      }
      return () => {
        for (const end of ends) end();
      };
    }
  };
}

/** The element's own sheet in `root`: a constructed one, which a page's `style-src` does not stop. */
function ownSheet(root: ShadowRoot): (isTall: boolean) => void {
  if ('adoptedStyleSheets' in root && typeof CSSStyleSheet.prototype.replaceSync === 'function') {
    const sheet = new CSSStyleSheet();
    root.adoptedStyleSheets = [sheet];
    return (isTall) => sheet.replaceSync(sheetOf(isTall));
  }
  const style = root.appendChild(document.createElement('style'));
  return (isTall) => {
    style.textContent = sheetOf(isTall);
  };
}

const wordsOf = (e: unknown) => `Mol* could not be loaded. ${e instanceof Error ? e.message : String(e)}`;

const About = Symbol.for('molstar.mvs-story');

/** Defines `<mvs-story>` once a page; one that is there stays, and the console says so. */
export function defineMvsStory(options: MvsStoryOptions = {}): boolean {
  if (typeof customElements === 'undefined') return false;
  const own = `${PLUGIN_VERSION} (${import.meta.url})`;
  const there = customElements.get(MvsStoryTag) as { [About]?: string } | undefined;
  if (there) {
    if (there[About] !== own)
      console.warn(`<${MvsStoryTag}> is ${there[About] ?? 'of another script'} on this page; ${own} is not used.`);
    return false;
  }
  customElements.define(MvsStoryTag, Object.assign(createMvsStoryClass(options), { [About]: own }));
  return true;
}
