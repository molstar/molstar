/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The extensions' part of the session (plugin › Session › Extensions): each active extension's transformers, kinds and
// v5 translators, and each lazy stub's declared kinds, v5 ids and custom properties, so a session naming one loads its
// owner first (EC-140). The language is rebuilt when the list changes (`revision`).

import type { StateTransformer } from '@molstar/core/state';
import type { FeatureSession, SessionKind, V5Translator } from '../session/types.js';

/** What a stub declares of the session: its kinds and the v5 transformer ids it translates. */
export interface StubSession {
  readonly kinds?: readonly string[];
  readonly v5?: readonly string[];
  /**
   * The custom properties its part registers (their descriptor names): a session whose properties node names one loads
   * the part first, or the node's params for it are lost (plugin › Loading › Hierarchy).
   */
  readonly properties?: readonly string[];
}

export class SessionContributions {
  readonly #active = new Map<string, FeatureSession>();
  readonly #lazy = new Map<string, StubSession>();
  #revision = 0;

  /** Raised by every change: what the session language was built from changed. */
  get revision(): number {
    return this.#revision;
  }

  /** An active extension's session part; the returned function takes it out. */
  add(owner: string, session: FeatureSession | undefined): () => void {
    if (!session) return () => {};
    this.#active.set(owner, session);
    this.#revision++;
    return () => {
      if (this.#active.get(owner) !== session) return;
      this.#active.delete(owner);
      this.#revision++;
    };
  }

  /** A lazy stub's declared kinds and v5 ids; the returned function takes them out. */
  declare(owner: string, stub: StubSession | undefined): () => void {
    if (!stub) return () => {};
    this.#lazy.set(owner, stub);
    return () => {
      if (this.#lazy.get(owner) === stub) this.#lazy.delete(owner);
    };
  }

  transformers(): StateTransformer[] {
    return [...this.#active.values()].flatMap((s) => s.transformers ?? []);
  }

  kinds(): SessionKind[] {
    return [...this.#active.values()].flatMap((s) => s.kinds ?? []);
  }

  translators(): V5Translator[] {
    return [...this.#active.values()].flatMap((s) => s.translate ?? []);
  }

  /** The lazy owners, not active, declaring one of `kinds` (or, `v5`, one of these v5 ids), in declaration order. */
  owners(ids: Iterable<string>, v5 = false): string[] {
    const wanted = new Set(ids);
    const out: string[] = [];
    for (const [owner, stub] of this.#lazy) {
      if (this.#active.has(owner)) continue;
      if ((v5 ? stub.v5 : stub.kinds)?.some((k) => wanted.has(k))) out.push(owner);
      else if (!v5 && stub.properties?.some((p) => wanted.has(`property:${p}`))) out.push(owner);
    }
    return out;
  }
}
