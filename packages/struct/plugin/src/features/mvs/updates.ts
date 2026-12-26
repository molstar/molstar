/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The updates of each document of an app (plugin › Loading › MolViewSpec › A document of an app): which one is the
// newest. DOM-free, no runtime.

/** What an update asks for beyond its document. */
export interface Wishes {
  readonly retry?: boolean;
  readonly camera?: 'apply' | 'keep' | 'orientation';
}

/** An update's document, once it is read and valid. */
export interface ReadDocument {
  /** What it reads. */
  readonly files: ReadonlySet<string>;
  /** The camera it names, a digest: '' for none. */
  readonly camera: string;
}

const Strength = { apply: 3, orientation: 2, keep: 1 } as const;

/** An update's place among those of its document (plugin › Loading › MolViewSpec › One queue a name). */
export class Turn {
  readonly #queue: Queue;
  readonly #n: number;
  readonly #wishes: Wishes;
  #read: ReadDocument | undefined;
  #changed: (() => void)[] = [];

  constructor(queue: Queue, n: number, wishes: Wishes) {
    this.#queue = queue;
    this.#n = n;
    this.#wishes = wishes;
  }

  /** Its document is read and valid: it stands for those before it from now on. */
  ready(read: ReadDocument): void {
    this.#read = read;
    this.#queue.changed();
  }

  /** A newer one was applied: nothing is left for this one to do. */
  get isOvertaken(): boolean {
    return this.#queue.applied > this.#n;
  }

  /** The newest that is read, if newer: this one waits for what becomes of it. */
  get newer(): ReadDocument | undefined {
    const last = this.#queue.turns.filter((t) => t.#read).at(-1);
    return last && last.#n > this.#n ? last.#read : undefined;
  }

  /** What it asks for, with what those before it do that wait: their `retry`, and their word on the same camera. */
  get wishes(): Wishes {
    const older = this.#queue.turns.filter((t) => t.#n < this.#n);
    let { camera } = this.#wishes;
    if (!camera)
      for (const t of older.reverse()) {
        if (!t.#read || t.#read.camera !== this.#read?.camera) break;
        const theirs = t.#wishes.camera;
        if (theirs && (!camera || Strength[theirs] > Strength[camera])) camera = theirs;
      }
    const retry = this.#wishes.retry || older.some((t) => t.#wishes.retry);
    return { ...(retry ? { retry } : {}), ...(camera ? { camera } : {}) };
  }

  /** The next time one of the others is read or ends, or `signal` stops. */
  async change(signal: AbortSignal): Promise<void> {
    if (signal.aborted) return;
    let done!: () => void;
    const next = new Promise<void>((r) => {
      done = r;
    });
    this.#changed.push(done);
    signal.addEventListener('abort', done, { once: true });
    await next;
    // (left on, it keeps the plugin for as long as the caller keeps its signal)
    signal.removeEventListener('abort', done);
    this.#changed = this.#changed.filter((f) => f !== done);
  }

  tell(): void {
    for (const f of this.#changed) f();
  }

  /** It ended: applied, it overtakes those before it; else nothing of it is left. */
  end(applied: boolean): void {
    this.#queue.end(this, applied ? this.#n : 0);
  }
}

class Queue {
  turns: Turn[] = [];
  applied = 0;
  #last = 0;
  add(wishes: Wishes): Turn {
    const turn = new Turn(this, ++this.#last, wishes);
    this.turns.push(turn);
    return turn;
  }
  end(turn: Turn, applied: number) {
    if (!this.turns.includes(turn)) return;
    this.turns = this.turns.filter((t) => t !== turn);
    this.applied = Math.max(this.applied, applied);
    this.changed();
  }
  changed() {
    for (const t of this.turns) t.tell();
  }
}

export class DocumentUpdates {
  readonly #queues = new Map<string, Queue>();

  /** An update is asked for: its number is this call's place. */
  call(document: string, wishes: Wishes): Turn {
    let queue = this.#queues.get(document);
    if (!queue) this.#queues.set(document, (queue = new Queue()));
    return queue.add(wishes);
  }

  /** Whether an update of it waits or runs. */
  isBusy(document: string): boolean {
    return !!this.#queues.get(document)?.turns.length;
  }
}
