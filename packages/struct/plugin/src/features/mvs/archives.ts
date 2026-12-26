/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The files of opened `.mvsx` archives (plugin › Loading › MolViewSpec): held as long as the scene, the story or a
// step that can be undone or redone names them, so an undo past a second archive reads the first. What only the
// history holds is bounded with the steps' other bytes (plugin › History, Bounds).

import type { PluginContext } from '@molstar/engine/context';
import { Asset } from '@molstar/core/util/assets';
import type { HistoryModel } from '@molstar/ui/history/history-model';
import { codeMessage } from '../../reporting/codes.js';
import type { StructIssue } from '../../reporting/log.js';
import type { StructFeatureContext } from '../../spec.js';
import { securityPartOf } from '../security/index.js';
import type { MvsRuntimeSlot } from './index.js';

type Archive = string;
type Named = ReadonlySet<Archive>;
/** What the document named before a step and after it. */
interface StepNames {
  readonly before: Named;
  after: Named;
}

const None: Named = new Set();
const Address = /arcp:\/\/([^/"'\s)]+)\//g;
/** `loadMVSX`'s tag. */
const Tag = 'mvsx-file';

export interface ArchivesOptions {
  readonly engine: PluginContext;
  readonly history: HistoryModel<any>;
  /** The archives the read policy lets be read (`SecurityPart.archives`). */
  readonly allowed?: Set<string>;
  report(issue: StructIssue): void;
}

/** The plugin's archives, made by the first one opened. */
export function archivesOf(ctx: StructFeatureContext, slot: MvsRuntimeSlot): MvsxArchives {
  const security = securityPartOf(ctx.config);
  return (slot.archives ??= new MvsxArchives({
    engine: ctx.engine,
    history: ctx.models.history,
    report: ctx.report,
    ...(security ? { allowed: security.archives } : {}),
  }));
}

export class MvsxArchives {
  /** Each archive's size, the oldest opened first. */
  readonly #held = new Map<Archive, number>();
  readonly #steps = new Map<number, StepNames>();
  /** What a value names, by the value: a tree's params, a snapshot; nothing changes them in place. */
  readonly #names = new WeakMap<object, Named>();
  #now: Named = None;
  /** Those of loads under way: nothing names them yet. */
  readonly #opening = new Set<Named>();
  #said = false;
  readonly #subscriptions: { unsubscribe(): void }[];

  constructor(private readonly o: ArchivesOptions) {
    const { steps, redoable } = o.history;
    this.#subscriptions = [steps.subscribe(() => this.#moved()), redoable.subscribe(() => this.#moved())];
  }

  dispose() {
    for (const s of this.#subscriptions) s.unsubscribe();
  }

  /**
   * The archives at `urls` were opened, their files held (`loadMVSX`): kept until the returned function is called, the
   * load over, then for as long as something names them.
   */
  opened(urls: readonly string[]): () => void {
    const ids = new Set(urls.map((url) => new URL(url).host));
    this.#opening.add(ids);
    this.#release(this.#live());
    for (const id of ids) {
      this.#held.delete(id);
      this.#held.set(
        id,
        this.#files(id).reduce((n, f) => n + f.file.size, 0),
      );
      this.o.allowed?.add(id);
    }
    return () => {
      if (!this.#opening.delete(ids)) return;
      this.#now = this.#scan();
      this.#release(this.#live());
    };
  }

  /**
   * The files a session holds of its archives, by address, held as an archive's are (`opened`). One whose address is an
   * open archive's stays that one's.
   */
  hold(files: ReadonlyMap<string, File>): () => void {
    const { asset } = this.o.engine.managers;
    const there = new Set(this.#held.keys());
    const urls = [...files.keys()].filter((url) => !there.has(new URL(url).host));
    for (const url of urls) asset.set(Asset.getUrlAsset(asset, url), files.get(url)!, { isStatic: true, tag: Tag });
    return this.opened([...files.keys()]);
  }

  #files(id: Archive) {
    return this.o.engine.managers.asset.assets.filter(
      (a) => a.tag === Tag && Asset.isUrl(a.asset) && a.asset.url.startsWith(`arcp://${id}/`),
    );
  }

  #moved() {
    if (!this.#held.size) {
      this.#steps.clear();
      return;
    }
    const { steps, redoable } = this.o.history;
    const top = steps.value[0];
    const now = this.#scan();
    if (top) {
      const known = this.#steps.get(top.id);
      if (known) known.after = now;
      else this.#steps.set(top.id, { before: this.#now, after: now });
    }
    this.#now = now;
    const kept = new Set([...steps.value.filter((s) => s.unsafe === undefined), ...redoable.value].map((s) => s.id));
    for (const id of this.#steps.keys()) if (!kept.has(id)) this.#steps.delete(id);
    this.#release(this.#live());
  }

  #live(): Set<Archive> {
    const live = new Set(this.#now);
    for (const ids of this.#opening) for (const id of ids) live.add(id);
    for (const { before, after } of this.#steps.values())
      for (const n of [before, after]) for (const id of n) live.add(id);
    return live;
  }

  #release(live: Named) {
    for (const id of [...this.#held.keys()]) if (!live.has(id)) this.#drop(id);
  }

  #drop(id: Archive) {
    for (const { asset } of this.#files(id)) this.o.engine.managers.asset.delete(asset);
    this.o.allowed?.delete(id);
    this.#held.delete(id);
  }

  /** What only the history holds, within `maxBytes` (`CheckpointLevel.boundHeld`): the oldest goes, said once. */
  bound(maxBytes: number): number {
    this.#moved();
    const undoOnly = [...this.#held].filter(([id]) => !this.#now.has(id) && ![...this.#opening].some((o) => o.has(id)));
    let bytes = undoOnly.reduce((n, [, size]) => n + size, 0);
    for (const [id, size] of undoOnly) {
      if (bytes <= maxBytes) break;
      this.#drop(id);
      bytes -= size;
      if (this.#said) continue;
      this.#said = true;
      const code = 'struct.history.archive-dropped';
      this.o.report({ code, severity: 'warning', message: codeMessage(code) });
    }
    return bytes;
  }

  /** The archives the scene and the story name now. */
  #scan(): Named {
    const out = new Set<Archive>();
    const add = (value: object | undefined) => {
      if (value) for (const id of this.#namesOf(value)) out.add(id);
    };
    const { state, managers } = this.o.engine;
    for (const cell of state.data.cells.values()) add(cell.transform.params as object | undefined);
    // (an edit makes another entry of the same values)
    for (const e of managers.snapshot.state.entries.toArray())
      for (const v of Object.values(e)) {
        if (typeof v === 'object') add(v ?? undefined);
        else for (const id of namesIn(v)) out.add(id);
      }
    return out;
  }

  /** A value is walked once, for as long as it lives. */
  #namesOf(value: object): Named {
    let names = this.#names.get(value);
    if (names) return names;
    const found = namesIn(value);
    names = found.size ? found : None;
    this.#names.set(value, names);
    return names;
  }
}

/**
 * The archives a value's strings name, one string at a time and each object in it once: the frames of a transition share
 * most of theirs, so written out as one text a story can be longer than a string can be.
 */
function namesIn(value: unknown): Set<Archive> {
  const found = new Set<Archive>();
  const seen = new Set<object>();
  const visit = (v: unknown) => {
    if (typeof v === 'string') {
      if (v.includes('arcp:')) for (const m of v.matchAll(Address)) found.add(m[1]);
      return;
    }
    // (an archive's bytes and a file are no text)
    if (typeof v !== 'object' || v === null || ArrayBuffer.isView(v) || v instanceof Blob || seen.has(v)) return;
    seen.add(v);
    if (Array.isArray(v)) {
      for (const x of v) if (typeof x !== 'number') visit(x);
      return;
    }
    for (const k of Object.keys(v)) {
      visit(k);
      const x = (v as Record<string, unknown>)[k];
      if (typeof x !== 'number') visit(x);
    }
  };
  visit(value);
  return found;
}
