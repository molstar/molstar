/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The unknown-hosts prompt's model (`_spec/security.md`, Security › Files): opening a file whose locations name hosts
// outside the list asks once for the whole file, before anything changes, naming each host and what it serves. The
// model is headless: a pending request that a host (the viewer's prompt, a test, a server's own rule) answers with
// Allow once or Cancel. Allowed hosts hold for that open only (`ReadScope.allowedHosts`).

import { Observable, type ReadonlyState, State } from '@molstar/core/reactive';
import type { ReadOrigin } from './codes.js';
import type { ReadJudgement, ReadScope } from './policy.js';

/** One host a file names, and what reads from it: "rcsb.org: 2 structures". */
export interface HostReads {
  readonly host: string;
  readonly reads: readonly { readonly what: string; readonly count: number }[];
}

/** A request waiting for its answer. */
export interface HostsRequest {
  readonly id: number;
  /** The file being opened, as shown (redacted by the caller). */
  readonly file?: string;
  readonly hosts: readonly HostReads[];
  /** "rcsb.org: 2 structures; files.example.org: 1 volume". */
  readonly summary: string;
}

/** `unasked`: nobody was there to ask (no prompt on the screen, no follower of `pending`), so the answer is no. */
export type HostsAnswer =
  | { readonly allowed: ReadonlySet<string> }
  | { readonly cancelled: true; readonly unasked?: true };

/**
 * The hosts among a file's locations that the person must confirm (`host-unconfirmed` for origin `file`), grouped
 * with what each serves, in the order first named.
 */
export function unconfirmedHosts(
  locations: readonly { readonly location: string; readonly what: string }[],
  judge: (location: string, scope: ReadScope) => ReadJudgement,
  origin: ReadOrigin = 'file',
): HostReads[] {
  const byHost = new Map<string, Map<string, number>>();
  for (const { location, what } of locations) {
    const j = judge(location, { origin });
    if (j.allowed || j.code !== 'struct.security.host-unconfirmed' || j.host === undefined) continue;
    let reads = byHost.get(j.host);
    if (!reads) byHost.set(j.host, (reads = new Map()));
    reads.set(what, (reads.get(what) ?? 0) + 1);
  }
  return [...byHost].map(([host, reads]) => ({ host, reads: [...reads].map(([what, count]) => ({ what, count })) }));
}

const plural = (what: string, n: number) => (n === 1 ? what : /(s|x|ch|sh)$/.test(what) ? `${what}es` : `${what}s`);

/** The prompt's one line: each host and what it serves. */
export function describeHosts(hosts: readonly HostReads[]): string {
  return hosts
    .map((h) => `${h.host}: ${h.reads.map((r) => `${r.count} ${plural(r.what, r.count)}`).join(', ')}`)
    .join('; ');
}

/** `state` for its readers; `gone` after one of them stops following it. */
class Followed<T> extends Observable<T> implements ReadonlyState<T> {
  constructor(
    private readonly state: State<T>,
    private readonly gone: () => void,
  ) {
    super();
  }

  get value(): T {
    return this.state.value;
  }

  listen(fn: (value: T) => void): () => void {
    const stop = this.state.listen(fn);
    return () => {
      stop();
      this.gone();
    };
  }

  override subscribe(...to: Parameters<State<T>['subscribe']>): ReturnType<State<T>['subscribe']> {
    const sub = this.state.subscribe(...to);
    sub.add(this.gone);
    return sub;
  }
}

/** The requests in the order asked; `pending` is the first, the one a prompt shows. */
export class HostsPromptModel {
  private readonly _pending = new State<HostsRequest | undefined>(undefined);
  private readonly queue: { request: HostsRequest; resolve: (a: HostsAnswer) => void; release: () => void }[] = [];
  private nextId = 1;

  /** The request waiting, or none. Who follows it asks it, in its own way. */
  readonly pending: ReadonlyState<HostsRequest | undefined> = new Followed(this._pending, () => this.unfollowed());
  private readonly _shown = new State<HostsRequest | undefined>(undefined);
  /** The same for a prompt that says whether it is on the screen (`drawn`): following it alone asks nobody. */
  readonly shown = this._shown.asReadonly;
  private readonly prompts = new Set<() => boolean>();

  /** A prompt drawn from `shown`, asking while `visible`; until the returned function, then `left`. */
  drawn(visible: () => boolean): () => void {
    this.prompts.add(visible);
    return () => void this.prompts.delete(visible);
  }

  /** Whether somebody follows `pending`, so asks in its own way. */
  get followed(): boolean {
    return this._pending.observed;
  }

  private someone(): boolean {
    return this.followed || [...this.prompts].some((visible) => visible());
  }

  /**
   * Asks once for a file's hosts. No host to ask about: allowed at once. Cancelled by `signal` (the open was cancelled)
   * or the model's disposal. With nobody to ask (`someone`) the answer is no, at once.
   */
  ask(hosts: readonly HostReads[], options: { file?: string; signal?: AbortSignal } = {}): Promise<HostsAnswer> {
    if (hosts.length === 0) return Promise.resolve({ allowed: new Set<string>() });
    if (options.signal?.aborted) return Promise.resolve({ cancelled: true });
    if (!this.someone()) return Promise.resolve({ cancelled: true, unasked: true });
    const request: HostsRequest = {
      id: this.nextId++,
      ...(options.file !== undefined ? { file: options.file } : {}),
      hosts,
      summary: describeHosts(hosts),
    };
    return new Promise<HostsAnswer>((resolve) => {
      const signal = options.signal;
      const onAbort = () => this.settle(request.id, { cancelled: true });
      signal?.addEventListener('abort', onAbort, { once: true });
      // the listener goes when the request settles: a long-lived signal holds no settled request
      this.queue.push({ request, resolve, release: () => signal?.removeEventListener('abort', onAbort) });
      this.show();
    });
  }

  /** The person's answer: Allow once (these hosts for this open) or Cancel (nothing opens). A stale id does nothing. */
  answer(id: number, answer: 'allow' | 'cancel'): boolean {
    const entry = this.queue.find((e) => e.request.id === id);
    if (!entry) return false;
    return this.settle(
      id,
      answer === 'allow' ? { allowed: new Set(entry.request.hosts.map((h) => h.host)) } : { cancelled: true },
    );
  }

  /** A prompt was taken away: with none left, what waits is answered no. What draws one calls it as it goes. */
  left(): void {
    if (!this.someone()) this.end({ cancelled: true, unasked: true });
  }

  /** Who asked in its own way stops, one still waiting: a prompt on the screen asks it, else it is answered no. */
  private unfollowed(): void {
    if (this.followed || !this.queue.length) return;
    // a moment later: one that follows it instead, and an answer given as it stopped, come first
    setTimeout(() => {
      const waits = this.queue[0]?.request;
      if (!waits || this.followed) return;
      if (this.someone()) this._shown.set({ ...waits });
      else this.left();
    });
  }

  /** Every request cancelled: the plugin is disposed. */
  dispose(): void {
    this.end({ cancelled: true });
  }

  private end(answer: HostsAnswer) {
    for (const e of this.queue.splice(0)) {
      e.release();
      e.resolve(answer);
    }
    this.show();
  }

  private settle(id: number, a: HostsAnswer): boolean {
    const i = this.queue.findIndex((e) => e.request.id === id);
    if (i < 0) return false;
    const [entry] = this.queue.splice(i, 1);
    entry.release();
    entry.resolve(a);
    this.show();
    return true;
  }

  private show() {
    this._pending.set(this.queue[0]?.request);
    this._shown.set(this.queue[0]?.request);
  }
}
