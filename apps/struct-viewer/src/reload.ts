/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What Reload does in the app (viewer › The app › Reload): offered where a chunk is gone since the page was opened. The
// scene is kept over it; what cannot be kept is asked about first. In the start; what saves the scene is fetched ahead,
// once the app is up: no chunk comes then.

import type { StructIssue, StructPlugin } from '@molstar/struct-plugin';
import type { StructViewer } from '@molstar/struct-viewer';
import { browserPorts } from '@molstar/struct-viewer/browser-ports';
import { LoadOnce } from '@molstar/ui/load-once';

/** What `session.save` runs: once it is in the page, a save asks for no chunk. */
export const sessionCode = new LoadOnce(() => import('@molstar/struct-plugin/session/io'));

/** Fetches it when the plugin is at rest and the page idle, so the start pays nothing for it; returns the cancel. */
export function fetchSessionCode(plugin: StructPlugin, loaded: Promise<unknown>): () => void {
  let isOff = false;
  const fetch = () => {
    // (one that does not come: Reload asks first)
    if (!isOff) sessionCode.load().catch(() => {});
  };
  const rest = () => plugin.settle({ frames: false, onTimeout: 'resolve' });
  loaded
    .then(rest, rest)
    .then(() => {
      if (typeof requestIdleCallback === 'function') requestIdleCallback(fetch, { timeout: 2000 });
      else setTimeout(fetch, 200);
    })
    .catch(() => {});
  return () => {
    isOff = true;
  };
}

/** The tab's own storage (`sessionStorage`): it outlives a reload; any script of the origin can write it. */
export type TabStorage = Pick<Storage, 'getItem' | 'setItem' | 'removeItem'>;

export interface ReloadPage {
  /** None where the browser refuses it. */
  readonly storage?: TabStorage;
  /** Its address now. */
  address(): string;
  reload(): void;
  /** Whether it started by a reload; undefined: the browser does not tell. */
  isReload?(): boolean | undefined;
  /** A file for the person; default the page's download. */
  save?(file: { name: string; bytes: Uint8Array }): unknown;
  /** How long the scene is waited for (a load at work may never end), ms. */
  readonly waitMs?: number;
}

const Key = 'struct-viewer/reload';
/** The second guard: past this a record was left by a reload that did not come (a slow start after a deploy is less). */
const FreshMs = 600_000;
/** An offer to read and answer (ui's status §1). */
const OfferMs = 20_000;

/** The page itself. */
export function thisPage(): ReloadPage {
  let storage: TabStorage | undefined;
  try {
    storage = sessionStorage;
  } catch {
    // (blocked: the reload asks)
  }
  return {
    ...(storage ? { storage } : {}),
    address: () => location.href,
    reload: () => location.reload(),
    isReload: () => {
      const [nav] = performance.getEntriesByType?.('navigation') ?? [];
      return nav && (nav as PerformanceNavigationTiming).type === 'reload';
    },
  };
}

const holdsNothing = ({ models }: StructPlugin) =>
  !models.session.summary.value &&
  !models.session.placeholders.value.length &&
  !models.snapshots.steps.value.length &&
  !models.loads.state.value.some((l) => l.state !== 'failed');

/** What a reload loses, in a few words (the actions stand beside them), and why. */
interface Lost {
  readonly text: string;
  readonly detail: string;
}

const AllLost = 'A reload loses the scene';

/** The scene as a reload keeps it, and what of it does not come back. */
interface Kept {
  readonly scene?: string;
  readonly lost?: Lost;
}

async function sceneOf(plugin: StructPlugin, waitMs: number): Promise<Kept> {
  const none = (detail: string): Kept => ({ lost: { text: AllLost, detail } });
  if (!sessionCode.value) return none('What keeps it is not loaded');
  // (a load at work is no part of what a save holds, and may never end)
  const { settled } = await plugin.settle({ timeoutMs: waitMs, frames: false, onTimeout: 'resolve' });
  if (!settled) return none('It is still at work');
  // a tree: what it reads from addresses; quiet, as it is no file of the person's
  const saved = await plugin.commands.run('session.save', { form: 'tree' }, { origin: 'person', quiet: true });
  if (!saved.ok) return none(saved.message);
  const { bytes, issues } = saved.value!;
  const scene = new TextDecoder().decode(bytes);
  // (another encoding than JSON is of large data: more than a tab keeps)
  if (!scene.startsWith('{')) return none('It is too large to keep');
  // (an access key is kept: in this tab, for the minute)
  const missing = issues.filter((i) => i.code !== 'struct.session.access-key');
  if (!missing.length) return { scene };
  const gone = missing.filter((i) => NotBack.has(i.code)).map((i) => i.source);
  return gone.length
    ? { scene, lost: { text: 'A reload loses a part of it', detail: `Does not come back: ${gone.join(', ')}` } }
    : { scene, lost: { text: 'A reload loses a part of it', detail: missing[0].message } };
}

/** What a save says of the parts an open does not read again; its `source` names them. */
const NotBack: ReadonlySet<string> = new Set(['struct.session.not-held', 'struct.session.not-read-again']);

/** The storage's record: whose it is and when it was left. */
interface KeptRecord {
  readonly address: string;
  readonly time: number;
  readonly scene: string;
}

/** Leaves the scene for the reload that comes next; false: the browser keeps it not, and nothing is left. */
function leave(page: ReloadPage, scene: string): boolean {
  drop(page);
  try {
    if (!page.storage) return false;
    const record: KeptRecord = { address: page.address(), time: Date.now(), scene };
    page.storage.setItem(Key, JSON.stringify(record));
    return true;
  } catch {
    drop(page);
    return false;
  }
}

function drop(page: ReloadPage) {
  try {
    page.storage?.removeItem(Key);
  } catch {
    // (blocked: there is none)
  }
}

/** The scene left for this reload, or why the record there is not used; neither for another address. */
function left(page: ReloadPage): { readonly scene?: string; readonly unused?: string } {
  let text: string | null | undefined;
  try {
    text = page.storage?.getItem(Key);
  } catch {
    // (blocked: there is none)
  }
  if (!text) return {};
  const r = recordOf(text);
  if (r && r.address === page.address()) {
    // (a clock set back makes no record old)
    if (page.isReload?.() !== false && Date.now() - r.time <= FreshMs) return { scene: r.scene };
  }
  drop(page);
  if (!r) return { unused: 'It cannot be read' };
  if (r.address !== page.address()) return {};
  return { unused: page.isReload?.() === false ? 'The page was opened anew' : 'It is too old' };
}

function recordOf(text: string): KeptRecord | undefined {
  try {
    const r = JSON.parse(text) as KeptRecord;
    return typeof r.address === 'string' && typeof r.time === 'number' && typeof r.scene === 'string' ? r : undefined;
  } catch {
    return undefined;
  }
}

/** A read refused by the policy: trying again changes nothing, and the reload asked about it. */
const isRefused = (i: StructIssue) => i.message.includes('SecurityRefusal');

/**
 * The page's Reload: the scene kept over it, or asked about first; and the scene that the reload before left, until it
 * is open (viewer › The app › Reload).
 */
export class AppReload {
  /** The scene to open in place of the address's loads: gone once it is open, or another one is made. */
  #scene: string | undefined;
  /** Why the scene that was left is not opened. */
  #unused: string | undefined;
  readonly #page: ReloadPage;
  #off: (() => void) | undefined;

  constructor(page: ReloadPage) {
    this.#page = page;
    const { scene, unused } = left(page);
    this.#scene = scene;
    this.#unused = unused;
  }

  get hasScene(): boolean {
    return this.#scene !== undefined;
  }

  dispose() {
    this.#off?.();
    this.#off = undefined;
  }

  #done() {
    this.#scene = undefined;
    drop(this.#page);
    this.dispose();
  }

  /**
   * Opens it: false where there is none, or it is no session. The text gives no trust: it is read as a file's
   * (`session.open`), for any script of the origin may have written it.
   */
  async open(plugin: StructPlugin, status: StructViewer['status']): Promise<boolean> {
    const scene = this.#scene;
    if (scene === undefined) return false;
    const r = await plugin.commands.run('session.open', { data: scene }, { origin: 'person', quiet: true });
    const retry = [{ label: 'Retry', run: () => void this.#again(plugin, status, scene) }];
    if (r.ok) {
      this.#done();
      const failed = r.value!.issues.filter((i) => i.code === 'struct.session.cell-failed' && !isRefused(i));
      if (failed.length)
        status.post('A part of the scene did not come back', 'warning', {
          detail: failed[0].message,
          ms: OfferMs,
          actions: retry,
        });
      return true;
    }
    const { code, data } = (r.detail ?? {}) as { code?: string; data?: { issues?: readonly StructIssue[] } };
    const why = data?.issues?.find((i) => i.code === 'struct.session.cell-failed' && !isRefused(i));
    if (code !== 'struct.session.nothing-made' || !why) {
      this.#done();
      // (nothing made and all of it refused: the reload asked about that)
      if (code !== 'struct.session.nothing-made') this.#unused = r.message;
      return false;
    }
    // its sources are down: kept for the Retry and for another reload, until the person makes another scene
    this.#off ??= plugin.models.session.summary.listen(() => {
      if (!holdsNothing(plugin)) this.#done();
    });
    status.post('The scene did not come back', 'error', { detail: why.message, actions: retry });
    return true;
  }

  /** Says that a scene was left and is not open; after the address's loads, whose words would take its place. */
  tellUnused(status: StructViewer['status']) {
    if (this.#unused)
      status.post('The scene before the reload did not open', 'warning', { detail: this.#unused, ms: OfferMs });
    this.#unused = undefined;
  }

  async #again(plugin: StructPlugin, status: StructViewer['status'], scene: string) {
    this.dispose();
    this.#scene = scene;
    await this.open(plugin, status);
  }

  /** `setPageReload`'s: the scene left and the page reloaded; asked first where not all of it comes back. */
  async run(plugin: StructPlugin, status: StructViewer['status']): Promise<void> {
    const page = this.#page;
    const waitMs = page.waitMs ?? 5000;
    if (holdsNothing(plugin)) {
      if (this.#scene === undefined) drop(page);
      else leave(page, this.#scene);
      return page.reload();
    }
    let { scene, lost } = await sceneOf(plugin, waitMs);
    if (!lost) {
      if (leave(page, scene!)) return page.reload();
      lost = { text: AllLost, detail: 'The browser does not keep it' };
    }
    const go = async () => {
      // the scene as it is now, what of it can be; left just before the reload
      if (scene !== undefined) ({ scene } = await sceneOf(plugin, waitMs));
      if (scene === undefined) drop(page);
      else leave(page, scene);
      page.reload();
    };
    // (no icons: on a narrow line they would stand for the words)
    const reload = { label: 'Reload', run: () => void go() };
    const save = async () => {
      const r = await plugin.commands.run('session.save', { form: 'archive' }, { origin: 'person' });
      // (one that failed is on the status line)
      if (!r.ok) return;
      await (page.save ?? browserPorts().save)(r.value!);
      status.post(`${r.message}. Open it after the reload.`, 'success', {
        log: false,
        ms: OfferMs,
        actions: [reload],
      });
    };
    status.post(lost.text, 'warning', {
      log: false,
      detail: lost.detail,
      ms: OfferMs,
      actions: [{ label: 'Save session', run: () => void save() }, reload],
    });
  }
}
