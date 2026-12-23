/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `<struct-viewer>` (viewer › Hosts › The custom element; F-API-6, EC-245): the element wraps `createStructViewerHost`,
// itself the target (no shadow root: the viewer's styles and its body-mounted menus are the page's). Its attributes are
// v5's URL parameters by name (`readHostParams`: `pdb`, `afdb`, `emdb`, `url` with `url-format`, `mvs-url`,
// `snapshot-url`, `theme`, `hide-controls`, `pixel-scale`, …): the options read when the viewer is made; a load's
// attribute changed loads what it names now (one loaded already is not loaded again); `theme`, `hide-controls` and
// `collapse-left-panel` follow their changes. Its `spec` property takes the plugin's and the viewer's specs; a new one
// makes the viewer again. Several on a page each own their viewer; one moved within the page keeps it, one leaving
// disposes it, and coming back makes a new one. The class is made by a function, so importing this module needs no DOM.

import { HostParamNames, readHostParams } from './host-params.js';
import {
  createStructViewerHost,
  type StructHostLoad,
  type StructHostOptions,
  type StructViewerHost,
  type StructViewerHostInit,
} from './host.js';
import type { StructPluginSpec } from '@molstar/struct-plugin';
import { setTheme } from './theme.js';
import { isThemeName } from '@molstar/ui/styles/theme';
import type { StructViewerSpec } from './spec.js';

/** The element's default tag (the design's). */
export const StructViewerElementTag = 'struct-viewer';

/** What the element's viewer is made from: the plugin's and the viewer's specs (a property, never an attribute). */
export interface StructViewerElementSpec {
  readonly plugin?: StructPluginSpec;
  readonly viewer?: StructViewerSpec;
}

export interface StructViewerElementOptions {
  /** The spec while the `spec` property is not set (default: the default plugin and viewer, the built-ins only). */
  readonly defaultSpec?: () => StructViewerElementSpec;
  /** Makes the viewer (default: `createStructViewerHost`); a host or a test passes its own (ports, a canvas host). */
  readonly create?: (target: HTMLElement, init: StructViewerHostInit) => Promise<StructViewerHost>;
}

export interface StructViewerElement extends HTMLElement {
  /** The specs the viewer is made from; setting them while connected makes the viewer again. */
  spec: StructViewerElementSpec | undefined;
  /** The viewer, while connected and made. */
  readonly viewer: StructViewerHost | undefined;
  /**
   * The viewer once it is made (the current one; a new promise after the element comes back or the spec changes);
   * rejects when making it fails (as the `error` event).
   */
  readonly ready: Promise<StructViewerHost>;
}

/** The attributes that load: a change loads what they name now. */
const LoadAttributes = new Set([
  'snapshot-id',
  'snapshot-url',
  'structure-url',
  'mvs-url',
  'mvs-data',
  'pdb',
  'pdb-ihm',
  'pdb-dev',
  'emdb',
  'afdb',
  'model-archive',
  'url',
]);

/** The attributes as the parameters' source: only the names the reader knows (a page's `class`, `id` are its own). */
function attributesOf(el: HTMLElement) {
  return {
    get: (name: string) => el.getAttribute(name),
    keys: () => HostParamNames.filter((n) => el.hasAttribute(n)),
  };
}

/**
 * What a load is, by its own source (never its modifiers or format): an entry by each id, a URL by its address, data
 * by itself. A change of `assembly` or `url-format` alone loads nothing again.
 */
function loadKeys(l: StructHostLoad): string[] {
  switch (l.kind) {
    case 'entry':
      return l.ids.map((id) => `entry:${l.source}:${id.toLowerCase()}`);
    case 'emdb':
      return [`emdb:${l.id}`];
    case 'snapshot-id':
      return [`snapshot-id:${l.id}`];
    case 'mvs-data':
      return [`mvs-data:${typeof l.data === 'string' ? l.data : l.data.length}`];
    default:
      return [`${l.kind}:${l.url}`];
  }
}

/** `l` less what was loaded already (an entry keeps only its new ids); none when nothing of it is new. */
function freshOf(l: StructHostLoad, loaded: ReadonlySet<string>): StructHostLoad | undefined {
  if (l.kind === 'entry') {
    const ids = l.ids.filter((id) => !loaded.has(`entry:${l.source}:${id.toLowerCase()}`));
    return ids.length ? { ...l, ids } : undefined;
  }
  return loadKeys(l).some((k) => loaded.has(k)) ? undefined : l;
}

/**
 * The element's defaults (a block that holds the viewer, `position: relative`, 320 px high), once a document and tag,
 * as a stylesheet of no specificity (`:where`): any rule of the page wins, never an inline style.
 */
function elementDefaults(el: HTMLElement) {
  const doc = el.ownerDocument;
  const tag = el.localName;
  if (doc.head.querySelector(`style[data-struct-viewer-element="${tag}"]`)) return;
  const style = doc.createElement('style');
  style.dataset.structViewerElement = tag;
  style.textContent = `:where(${tag}) { display: block; position: relative; min-height: 320px; }`;
  doc.head.prepend(style);
}

/** The element's class, over `options` (made when called, so the module imports without a DOM). */
export function createStructViewerElementClass(
  options: StructViewerElementOptions = {},
): new () => StructViewerElement {
  const create = options.create ?? createStructViewerHost;
  const defaultSpec = options.defaultSpec ?? ((): StructViewerElementSpec => ({}));

  return class extends HTMLElement implements StructViewerElement {
    static get observedAttributes(): readonly string[] {
      return HostParamNames;
    }

    #spec: StructViewerElementSpec | undefined;
    #viewer: StructViewerHost | undefined;
    /** Bumped when the spec changes and on leaving: a viewer made for an older one is disposed as it arrives. */
    #generation = 0;
    /** The generation the current viewer was made for. */
    #made = 0;
    /** Makes and disposals, one at a time and a microtask after the change that asked for them. */
    #queue: Promise<void> = Promise.resolve();
    #ready!: Promise<StructViewerHost>;
    #resolve!: (v: StructViewerHost) => void;
    #reject!: (e: unknown) => void;
    #settled = false;
    /** The loads run for the current viewer (by value): an attribute set again to one of them loads nothing. */
    #loaded = new Set<string>();
    /** The loads, one after the other (F-URL-1's order across changes). */
    #loads: Promise<void> = Promise.resolve();
    /** A load asked for this task: the attributes changed together load once, a microtask later. */
    #loadAsked = false;

    constructor() {
      super();
      this.#newReady();
    }

    get spec(): StructViewerElementSpec | undefined {
      return this.#spec;
    }
    set spec(spec: StructViewerElementSpec | undefined) {
      this.#spec = spec;
      this.#generation++;
      if (this.#settled) this.#newReady();
      if (this.isConnected) this.#sync();
    }

    get viewer(): StructViewerHost | undefined {
      return this.#viewer;
    }

    get ready(): Promise<StructViewerHost> {
      return this.#ready;
    }

    connectedCallback(): void {
      elementDefaults(this);
      this.#sync();
    }

    disconnectedCallback(): void {
      // moved within the page (disconnected and connected in one task): keep the viewer
      queueMicrotask(() => {
        if (this.isConnected) return;
        this.#generation++;
        this.#sync();
      });
    }

    attributeChangedCallback(name: string, old: string | null, value: string | null): void {
      const host = this.#viewer;
      if (!host || old === value) return;
      if (LoadAttributes.has(name) || name.endsWith('-format') || name.endsWith('-is-binary')) this.#askLoad(host);
      else if (name === 'theme' && isThemeName(value)) void setTheme(host.plugin, value);
      else if (name === 'hide-controls' || name === 'collapse-left-panel') this.#applyPanel(host);
    }

    #applyPanel(host: StructViewerHost): void {
      const panel = readHostParams(attributesOf(this)).options.panel ?? 'full';
      void (host.plugin.commands as unknown as UntypedRun).run('view.set-layout', { panel }, { origin: 'host' });
    }

    /**
     * The followed options changed while the viewer was being made (between connect and `ready`): applied now that it
     * exists. One read at creation only that changed then is said in the log: it applies when the viewer is made again.
     */
    #catchUp(host: StructViewerHost, made: StructHostOptions): void {
      const now = readHostParams(attributesOf(this)).options;
      if (now.theme !== made.theme && now.theme) void setTheme(host.plugin, now.theme);
      if (now.panel !== made.panel) this.#applyPanel(host);
      const late = (Object.keys({ ...made, ...now }) as (keyof StructHostOptions)[]).filter(
        (k) => k !== 'theme' && k !== 'panel' && JSON.stringify(now[k]) !== JSON.stringify(made[k]),
      );
      if (late.length)
        host.plugin.models.log.write({
          text: `<${this.localName}> ${late.join(', ')} changed while the viewer was made: read when it is made again`,
          kind: 'warning',
          source: 'element',
        });
    }

    #newReady() {
      this.#settled = false;
      this.#ready = new Promise((resolve, reject) => {
        this.#resolve = resolve;
        this.#reject = reject;
      });
      // handled here too: a page that never reads `ready` gets the `error` event, not an unhandled rejection
      this.#ready.catch(() => {});
    }

    /** Brings the viewer in line with the element: none while it is off the page, one made for the current spec. */
    #sync(): void {
      this.#queue = this.#queue
        .then(async () => {
          const want = this.isConnected;
          if (this.#viewer && (!want || this.#made !== this.#generation)) await this.#dispose();
          if (want && !this.#viewer) await this.#make();
        })
        .catch((e) => console.error(e));
    }

    async #make(): Promise<void> {
      const generation = this.#generation;
      if (this.#settled) this.#newReady();
      const spec = this.#spec ?? defaultSpec();
      const params = readHostParams(attributesOf(this));
      let host: StructViewerHost;
      try {
        host = await create(this, {
          ...(spec.plugin ? { pluginSpec: spec.plugin } : {}),
          ...(spec.viewer ? { viewerSpec: spec.viewer } : {}),
          options: params.options,
        });
      } catch (error) {
        if (generation === this.#generation) {
          this.#settled = true;
          this.#reject(error);
          this.dispatchEvent(new CustomEvent('error', { detail: { error } }));
          console.error(error);
        }
        return;
      }
      if (generation !== this.#generation) {
        await host.dispose();
        return;
      }
      this.#viewer = host;
      this.#made = generation;
      this.#loaded = new Set();
      for (const p of params.problems)
        host.plugin.models.log.write({ text: `<${this.localName}> ${p}`, kind: 'warning', source: 'element' });
      this.#settled = true;
      this.#resolve(host);
      this.dispatchEvent(new CustomEvent('ready', { detail: { viewer: host } }));
      this.#catchUp(host, params.options);
      this.#askLoad(host);
    }

    async #dispose(): Promise<void> {
      const host = this.#viewer;
      this.#viewer = undefined;
      if (!host) return;
      if (this.#settled) this.#newReady();
      await host.dispose();
    }

    /** A load of what the attributes name, a microtask later: the changes of one task (`url`, `url-format`) load once. */
    #askLoad(host: StructViewerHost): void {
      if (this.#loadAsked) return;
      this.#loadAsked = true;
      queueMicrotask(() => {
        this.#loadAsked = false;
        if (this.#viewer !== host) return;
        this.#loads = this.#loads.then(() => this.#load(host));
      });
    }

    /** The loads the attributes name now that were not run for this viewer, in F-URL-1's order; never rejects. */
    async #load(host: StructViewerHost): Promise<void> {
      if (this.#viewer !== host) return;
      const fresh = readHostParams(attributesOf(this)).loads.flatMap((l) => freshOf(l, this.#loaded) ?? []);
      for (const l of fresh) for (const k of loadKeys(l)) this.#loaded.add(k);
      // the attributes are the page's markup, as a link's parameters: read as `url` ("one name does the same in both")
      if (fresh.length) await host.loadAs('url', ...fresh);
    }
  };
}

/**
 * Defines `<struct-viewer>` (or `tag`) once: a second call, or a page that defined it already, keeps the first.
 * Returns whether this call defined it.
 */
export function defineStructViewerElement(
  options: StructViewerElementOptions & { readonly tag?: string } = {},
): boolean {
  const tag = options.tag ?? StructViewerElementTag;
  if (typeof customElements === 'undefined' || customElements.get(tag)) return false;
  customElements.define(tag, createStructViewerElementClass(options));
  return true;
}

interface UntypedRun {
  run(id: string, args: object, options: { origin: 'host' }): Promise<unknown>;
}
