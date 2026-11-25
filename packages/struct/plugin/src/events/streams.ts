/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `plugin.events` and `plugin.on` (plugin › Events): a stream per kind over the registry's delivery (the behaviors
// first, then these), opened on the first subscriber and closed with the last, so with no subscriber the registry
// hears nobody and no event object is made (plugin › Performance). A subscriber that throws is the plugin's log's
// (`struct.behavior.listener-threw`), never the process-wide handler; `dispose` completes every stream.

import { Observable, type PartialObserver, Subscriber, type Subscription } from '@molstar/core/reactive';
import type { EventOf, ModifierKeys, StructEventKind } from '../behaviors/types.js';
import type { EventFilter, StructEvents } from './types.js';

/** What the streams need of the registry: a listener per kind, and where a throw is said. */
export interface EventSource {
  listen(kind: string, fn: (e: unknown) => void): () => void;
  threw(kind: string, e: unknown): void;
}

/** Keys a reader probes on any object (a promise check, a printer): never a stream. */
const NotKinds = new Set(['then', 'toJSON', 'constructor', 'asymmetricMatch', 'nodeType', '$$typeof']);

class EventStream<T> extends Observable<T> {
  constructor(
    private readonly kind: string,
    private readonly owner: StructEventStreams,
  ) {
    super();
  }

  protected override _subscribe(subscriber: Subscriber<T>) {
    return this.owner.open(this.kind, subscriber as Subscriber<unknown>);
  }

  override subscribe(o?: PartialObserver<T> | ((value: T) => void) | null): Subscription {
    if (typeof o === 'function') {
      const fn = o;
      o = (v: T) => {
        try {
          fn(v);
        } catch (e) {
          this.owner.source.threw(this.kind, e);
        }
      };
    } else if (o && !(o instanceof Subscriber) && o.next) {
      const observer = o;
      o = {
        ...observer,
        next: (v: T) => {
          try {
            observer.next!(v);
          } catch (e) {
            this.owner.source.threw(this.kind, e);
          }
        },
      };
    }
    return super.subscribe(o);
  }
}

const modifiersMatch = (want: Partial<ModifierKeys>, have: ModifierKeys | undefined) => {
  if (!have) return false;
  for (const k of ['shift', 'alt', 'control', 'meta'] as const)
    if (want[k] !== undefined && want[k] !== have[k]) return false;
  return true;
};

/** Whether `e` passes `filter`: each field checked where the event has it, an event without it never passes. */
export function passes(e: unknown, filter: EventFilter): boolean {
  const ev = e as { surface?: string; button?: number; modifiers?: ModifierKeys };
  if (filter.surface !== undefined && ev.surface !== filter.surface) return false;
  if (filter.button !== undefined && ev.button !== filter.button) return false;
  if (filter.modifiers && !modifiersMatch(filter.modifiers, ev.modifiers)) return false;
  return true;
}

export class StructEventStreams {
  readonly #streams = new Map<string, EventStream<unknown>>();
  readonly #open = new Set<Subscriber<unknown>>();
  #disposed = false;
  /** `plugin.events`: a stream for any kind, made on first read; `ext[id][name]` for an extension's. */
  readonly events: StructEvents;

  constructor(readonly source: EventSource) {
    const stream = (kind: string) => {
      let s = this.#streams.get(kind);
      if (!s) this.#streams.set(kind, (s = new EventStream(kind, this)));
      return s;
    };
    const ext = new Proxy({} as Record<string, unknown>, {
      get: (_, id) =>
        typeof id !== 'string' || NotKinds.has(id)
          ? undefined
          : new Proxy({} as Record<string, unknown>, {
              get: (__, name) =>
                typeof name !== 'string' || NotKinds.has(name) ? undefined : stream(`ext.${id}.${name}`),
            }),
    });
    this.events = new Proxy({} as StructEvents, {
      get: (_, kind) => {
        if (kind === 'ext') return ext;
        return typeof kind !== 'string' || NotKinds.has(kind) ? undefined : stream(kind);
      },
    });
  }

  /** A subscriber of `kind`: the registry's listener while it is open. */
  open(kind: string, subscriber: Subscriber<unknown>): () => void {
    if (this.#disposed) {
      subscriber.complete();
      return () => {};
    }
    this.#open.add(subscriber);
    const off = this.source.listen(kind, (e) => subscriber.next(e));
    return () => {
      off();
      this.#open.delete(subscriber);
    };
  }

  /** `plugin.on`: a listener of `kind` passing `filter`; returns the unlisten. */
  on<K extends StructEventKind>(kind: K, fn: (e: EventOf<K>) => void, filter?: EventFilter): () => void {
    const s = this.events[kind] as Observable<EventOf<K>>;
    const sub = s.subscribe(filter ? (e) => passes(e, filter) && fn(e) : fn);
    return () => sub.unsubscribe();
  }

  /** The subscribers open now (0 after `dispose`). */
  get observers(): number {
    return this.#open.size;
  }

  dispose(): void {
    this.#disposed = true;
    for (const s of [...this.#open]) s.complete();
    this.#open.clear();
  }
}
