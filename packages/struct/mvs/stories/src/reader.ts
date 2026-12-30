/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The reading of one story, without a page: where its opening is, what is told now, what is missing, what runs. The page
// (`page.tsx`) shows it; a test reads it.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { LoadMvsResult, StructPlugin } from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';
import { isSessionAddress } from '@molstar/struct-plugin/session-scene';
import { sentence, whyNotRead } from './words.js';

/** A document's text or bytes, or its address; `read` when it is made only as it is opened (an example). */
export type StorySource =
  | { readonly data: string | Uint8Array }
  | { readonly url: string }
  | { readonly read: () => Promise<string> };

/** Whether a story is a session saved from the viewer, told by its address. */
export const isSessionSource = (source: StorySource): boolean => 'url' in source && isSessionAddress(source.url);

/** The step in the address: what it names now, and how the page says the one shown. */
export interface StepPlace {
  /** Follows the address: a link followed, one typed. */
  readonly named: ReadonlyState<string | undefined>;
  /** The address names this one from now on, in place of the last: Back leaves the story, it does not leaf through it. */
  show(key: string): void;
}

export interface ToldStep {
  readonly key: string;
  readonly title: string;
  readonly description: string;
}

/** What the page tells now. */
export interface Told {
  readonly title?: string;
  readonly steps: readonly ToldStep[];
  readonly index: number;
  /** Its text is there, its first scene not yet: no step to go to. */
  readonly isComing: boolean;
}

export type Opening =
  | { readonly kind: 'opening' }
  | { readonly kind: 'open'; readonly file?: () => File }
  | { readonly kind: 'failed'; readonly why: string };

/** What the page does now, once it takes long. */
export interface Busy {
  readonly words: string;
  /** It takes so long that it may be stopped. */
  readonly canStop: boolean;
}

/** How long work says nothing, and how long until it can be stopped (ms). */
export const Quiet = 400;
export const Patience = 10_000;

export interface ReaderOptions {
  readonly source: StorySource;
  readonly step?: StepPlace;
  /**
   * Whose word the source is: `host`, the page's own (it may name what it could read itself); default `url`, an address's,
   * which may be a stranger's. What the document names is a file's either way.
   */
  readonly readBy?: 'host' | 'url';
  /** The color behind a step that names none; default MolViewSpec's, white. */
  readonly background?: () => number | undefined;
}

export class StoryReader {
  readonly #opening = new State<Opening>({ kind: 'opening' });
  readonly #failedStep = new State<string | undefined>(undefined);
  readonly #waited = new State<'none' | 'quiet' | 'long'>('none');
  readonly #ends: (() => void)[] = [];
  #isDisposed = false;

  readonly opening: ReadonlyState<Opening> = this.#opening.asReadonly;
  readonly told: ReadonlyState<Told | undefined>;
  /** What is not as the story says, in a line over the text; none when all is there. */
  readonly trouble: ReadonlyState<string | undefined>;
  readonly busy: ReadonlyState<Busy | undefined>;

  constructor(
    readonly plugin: StructPlugin,
    private readonly options: ReaderOptions,
  ) {
    const { snapshots, tasks } = plugin.models;
    this.told = derive(
      [snapshots.coming, snapshots.steps, snapshots.asked, snapshots.current, snapshots.title],
      (coming, steps, asked, current, title): Told | undefined => {
        if (coming)
          return {
            ...(coming.title ? { title: coming.title } : {}),
            steps: coming.steps,
            index: coming.first,
            isComing: true,
          };
        if (!steps.length) return undefined;
        const index = Math.max(
          0,
          // (the one asked for is told at once, the old scene there until its own is)
          steps.findIndex((s) => s.key === (asked ?? current)),
        );
        return { ...(title ? { title } : {}), steps, index, isComing: false };
      },
    );
    const isOnItsWay = derive([snapshots.coming, snapshots.asked], (coming, asked) => !!coming || asked !== undefined);
    this.trouble = derive([this.#failedStep, snapshots.missing, isOnItsWay], (failed, missing, comes) => {
      if (comes) return undefined;
      if (failed) return `This step could not be shown. ${failed}`;
      if (!missing.length) return undefined;
      const [{ what, why }] = missing;
      const more = missing.length > 1 ? ` and ${missing.length - 1} more` : '';
      return `Something is missing from this scene: ${what}${more}. ${sentence(why)}`;
    });
    this.busy = derive([this.#waited, tasks.list], (waited, list): Busy | undefined => {
      const last = list.at(-1);
      const words = last?.message ?? last?.label;
      if (waited === 'none' || !words) return undefined;
      return { words, canStop: waited === 'long' && list.some((t) => t.parent === undefined && t.cancellable) };
    });
    this.#follow();
  }

  /** The load of the story; again after a failure, or for what is missing: at the step that shows. */
  async open(): Promise<void> {
    const { plugin, options } = this;
    const { source } = options;
    this.#opening.set({ kind: 'opening' });
    this.#failedStep.set(undefined);
    try {
      const from = 'read' in source ? { data: await source.read() } : source;
      const firstSnapshot = plugin.models.snapshots.current.value ?? options.step?.named.value;
      if ('url' in from && isSessionSource(from)) return await this.#openSession(from.url, firstSnapshot);
      const background = options.background?.();
      const r = await plugin.api.data.loadMvs(
        {
          ...from,
          partial: true,
          ...(firstSnapshot ? { firstSnapshot } : {}),
          ...(background !== undefined ? { background } : {}),
        },
        { origin: options.readBy ?? 'url' },
      );
      if (this.#isDisposed) return;
      if (r.ok)
        this.#opening.set({
          kind: 'open',
          ...((r.value as LoadMvsResult | undefined)?.file ? { file: r.value!.file } : {}),
        });
      else
        this.#opening.set({
          kind: 'failed',
          why:
            r.code === 'aborted'
              ? 'It was stopped.'
              : whyNotRead(sentence(r.message), 'url' in source ? source.url : ''),
        });
    } catch (e) {
      if (!this.#isDisposed)
        this.#opening.set({ kind: 'failed', why: sentence(e instanceof Error ? e.message : String(e)) });
    }
  }

  /** A session's story, at its first step wherever it was when it was saved. */
  async #openSession(url: string, first: string | undefined): Promise<void> {
    const { commands, models } = this.plugin;
    const origin = this.options.readBy ?? 'url';
    const r = await commands.run('session.open', { url, confirm: true }, { origin });
    if (this.#isDisposed) return;
    const failed = (why: string) => this.#opening.set({ kind: 'failed', why });
    if (!r.ok) return failed(r.code === 'aborted' ? 'It was stopped.' : whyNotRead(sentence(r.message), url));
    const { steps, current } = models.snapshots;
    if (!steps.value.length) return failed('This session has no steps to tell: a scene alone is shown by `mount`.');
    const step = steps.value.find((s) => s.key === first) ?? steps.value[0];
    if (step.key !== current.value) await commands.run('snapshot.apply', { key: step.key }, { origin });
    if (!this.#isDisposed) this.#opening.set({ kind: 'open' });
  }

  /** The step before (-1) or after (1); none past the ends, unless the steps go round. */
  go(by: -1 | 1, wrap = false): void {
    const told = this.told.value;
    if (!told || told.isComing) return;
    const n = told.steps.length;
    const to = told.steps[wrap ? (told.index + by + n) % n : told.index + by];
    if (to) this.show(to.key);
  }

  show(key: string | undefined): void {
    if (key !== undefined) this.run('snapshot.apply', { key });
  }

  /** A command by an id held as text, as the person's; one that fails is said by what shows it. */
  run(id: string, args: object = {}): void {
    const { commands } = this.plugin as unknown as {
      commands: { run(id: string, args: object, options: { origin: 'person' }): Promise<unknown> };
    };
    void commands.run(id, args, { origin: 'person' });
  }

  /** What runs now, stopped. */
  stop(): void {
    const { tasks } = this.plugin.models;
    for (const t of tasks.list.value) if (t.parent === undefined && t.cancellable) tasks.cancel(t.id);
  }

  dispose(): void {
    this.#isDisposed = true;
    for (const end of this.#ends.splice(0)) end();
  }

  #follow() {
    const { plugin, options } = this;
    const { snapshots, tasks } = plugin.models;
    const off = (s: { unsubscribe(): void }) => void this.#ends.push(() => s.unsubscribe());

    let timers: ReturnType<typeof setTimeout>[] = [];
    const stopTimers = () => {
      for (const t of timers) clearTimeout(t);
      timers = [];
    };
    off(
      tasks.busy.subscribe((isBusy) => {
        stopTimers();
        if (!isBusy) return this.#waited.set('none');
        timers = [
          setTimeout(() => this.#waited.set('quiet'), Quiet),
          setTimeout(() => this.#waited.set('long'), Patience),
        ];
      }),
    );
    this.#ends.push(stopTimers);

    // a step that could not be shown, whatever asked for it: the bar, a link, a key
    this.#ends.push(
      plugin.on('command', ({ id, result }) => {
        if (id !== 'snapshot.apply' && id !== 'snapshot.next' && id !== 'snapshot.previous') return;
        this.#failedStep.set(result.ok || result.code === 'aborted' ? undefined : sentence(result.message));
      }),
    );

    const { step } = options;
    if (!step) return;
    let first: string | undefined;
    off(
      snapshots.current.subscribe((key) => {
        if (key === undefined) return;
        // the address stays as it was given until the reader goes on
        if (first === undefined) first = key;
        else if (key !== first || step.named.value !== undefined) step.show(key);
      }),
    );
    off(
      step.named.subscribe((key) => {
        if (key === undefined || key === snapshots.current.value) return;
        if (snapshots.steps.value.some((s) => s.key === key)) this.show(key);
      }),
    );
  }
}
