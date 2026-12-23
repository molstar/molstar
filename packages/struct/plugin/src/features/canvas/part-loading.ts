/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The lazy canvas parts of a composition, loading (plugin › Canvas › Parts): each fetched once when first needed and
// registered with the engine, whose canvas then draws the value it kept for it. A failure is reported, kept while the
// part is still asked for (turned off, or asked for by an image, the next use fetches it again) and never changes what
// was asked for.

import type { PluginRegistryEntry } from '@molstar/engine/spec';
import { codeMessage } from '../../reporting/codes.js';
import { codedError } from '../../reporting/errors.js';
import type { StructIssue } from '../../reporting/log.js';
import type { CanvasUse, LazyCanvasPart } from './part.js';

export interface PartLoadingEnv {
  register(entry: PluginRegistryEntry): () => void;
  /** Whether the canvas there is draws with what is registered: not with none attached, nor with lists of its own. */
  joins(kind: LazyCanvasPart['kind']): boolean;
  report(issue: StructIssue): void;
  /** After a part starts loading, loaded or failed. */
  changed(): void;
}

export class PartLoading {
  /** Each part's load, in flight or done; a failed one is taken out. */
  readonly #loads = new Map<string, Promise<void>>();
  readonly #loading = new Set<string>();
  readonly #failed = new Map<string, string>();
  readonly #undo: (() => void)[] = [];
  #disposed = false;

  constructor(
    readonly parts: readonly LazyCanvasPart[],
    private readonly env: PartLoadingEnv,
  ) {}

  /** The parts on their way, by id. */
  get loading(): readonly string[] {
    return [...this.#loading];
  }

  /** Why each part that could not be loaded is missing, by id. */
  get failed(): Readonly<Record<string, string>> {
    return Object.fromEntries(this.#failed);
  }

  /** Starts what `use` needs. A part that failed is not tried again until `use` stopped needing it once. */
  follow(use: CanvasUse): void {
    let cleared = false;
    for (const p of this.parts) {
      if (!this.#needed(p, use)) cleared = this.#failed.delete(p.id) || cleared;
      else if (!this.#failed.has(p.id)) this.#load(p).catch(() => {});
    }
    if (cleared) this.env.changed();
  }

  /** Resolves once everything `use` needs is loaded, a failed part tried again; rejects with the first failure. */
  async ready(use: CanvasUse): Promise<void> {
    await Promise.all(this.parts.filter((p) => this.#needed(p, use)).map((p) => this.#load(p)));
  }

  #needed(part: LazyCanvasPart, use: CanvasUse): boolean {
    return this.env.joins(part.kind) && part.needed(use);
  }

  #load(part: LazyCanvasPart): Promise<void> {
    let load = this.#loads.get(part.id);
    if (!load) {
      this.#failed.delete(part.id);
      this.#loading.add(part.id);
      load = this.#fetch(part);
      this.#loads.set(part.id, load);
      this.env.changed();
    }
    return load;
  }

  async #fetch(part: LazyCanvasPart): Promise<void> {
    try {
      // a throw at once is a failure as a rejection is
      const { entry } = await (async () => part.load())();
      if (this.#disposed) return;
      this.#loading.delete(part.id);
      this.#undo.push(this.env.register(entry));
    } catch (e) {
      if (this.#disposed) return;
      const code = 'struct.canvas.part-failed';
      const reason = e instanceof Error ? e.message : String(e);
      const message = codeMessage(code, { part: part.title, message: reason });
      this.#loading.delete(part.id);
      this.#loads.delete(part.id);
      this.#failed.set(part.id, reason);
      this.env.report({ code, severity: 'error', message });
      throw codedError(code, message, undefined, e);
    } finally {
      if (!this.#disposed) this.env.changed();
    }
  }

  dispose(): void {
    this.#disposed = true;
    for (const undo of this.#undo.splice(0)) undo();
  }
}
