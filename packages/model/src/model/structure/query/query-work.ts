/**
 * Copyright (c) 2026 Mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type RuntimeContext, Task } from '@molstar/core/task';
import { now } from '@molstar/core/util/now';
import type { Structure } from '../structure.js';

// The work of queries, in steps (0.015 to 0.04 µs: a letter of a pattern times its states, a call at an atom). A query has
// a bound of its own (`QueryContext.spend`), and those of one load, or of one change of a scene, have one together: a
// thousand parts, each within its own, would hold a page for minutes. It is of one plugin: its structures know it
// (`QueryWorkMeter.owns`), so no other plugin of the page has a part in it.

/**
 * About half a second, and for the atoms of a large structure what a page waits for in one go; where it has its turns
 * meanwhile (`QueryTurns`), what several hundred parts ask of each atom: about a minute for the largest.
 */
const MaxTogether = 40_000_000;
const TogetherPerAtom = 3000;
const TogetherWithTurns = 10_000;
/** The page has its turn after so much work of queries (ms). */
const TurnMs = 50;
/** The clock is looked at after so many steps: a fraction of a ms. */
const StepsToLook = 10_000;
/** The most in one go: a query asked anew for each atom of another gives no turn. About 0.2 s. */
const MaxHeld = 6_000_000;
/** What the frames of an animation may take of a second of playing: from a quarter of it to a half. */
const MaxOfASecond = 15_000_000;
/** What reading a letter of a selection's text takes. */
const StepsOfALetter = 50;
/** The most answers of patterns kept: some tens of MB. */
const MaxAnswers = 500_000;
const MaxPatterns = 1000;

const Together =
  'Together the queries here ask and compare too much, so this one is not run. An edit or Retry runs it alone.';

/** A query that ended for its work: its own, or with the others of its load (`isTogether`). */
export class TooMuchWork extends Error {
  constructor(readonly isTogether: boolean) {
    super(
      isTogether
        ? Together
        : 'The query asks and compares too much: its calls, its patterns or the texts it puts together are too many, or too long.',
    );
  }
}

/** Whether an error's text, as a cell keeps it, is that of a query left out for the others of its load. */
export const isTooMuchTogether = (text: string | undefined): boolean => !!text?.includes(Together);

/** The patterns read so far with their answers, by text: asked once of each, however many atoms or queries have it. */
export class PatternAnswers {
  private readonly patterns = new Map<string, object>();
  private readonly answers = new WeakMap<object, Map<string, boolean>>();
  private kept = 0;

  /** The pattern `key` names, made where it is new. */
  get<T extends object>(key: string, make: () => T): T {
    let pattern = this.patterns.get(key) as T | undefined;
    if (!pattern) {
      pattern = make();
      if (this.patterns.size < MaxPatterns) this.patterns.set(key, pattern);
    }
    return pattern;
  }

  /** What `pattern` said of `text`; else asked and kept. */
  matches<T extends object>(pattern: T, text: string, ask: (pattern: T, text: string) => boolean): boolean {
    let answers = this.answers.get(pattern);
    if (!answers) this.answers.set(pattern, (answers = new Map()));
    let answer = answers.get(text);
    if (answer === undefined) {
      answer = ask(pattern, text);
      if (this.kept < MaxAnswers) {
        this.kept++;
        answers.set(text, answer);
      }
    }
    return answer;
  }
}

/**
 * When the queries of a change make room for the page: after `TurnMs` of their work, at the next place where one can
 * (`StructureQuery.ofParts`). What was done between them, by others, is not theirs to count.
 */
export class QueryTurns {
  /** The page is to have its turn. */
  isDue = false;
  private steps = 0;
  private held = 0;
  private worked = 0;
  private from = 0;

  /** `steps` were done by a query run in parts: whether a turn is due. One that gives none for too long ends. */
  tick(steps: number): boolean {
    this.steps += steps;
    if (this.isDue && (this.held += steps) > MaxHeld) throw new TooMuchWork(false);
    return this.steps < StepsToLook ? this.isDue : this.look();
  }

  private look(): boolean {
    const at = now();
    this.steps = 0;
    this.worked += at - this.from;
    this.from = at;
    return (this.isDue ||= this.worked >= TurnMs);
  }

  /** `work`, timed. */
  time<T>(work: () => T): T {
    this.from = now();
    try {
      return work();
    } finally {
      this.look();
    }
  }

  /** The page had its turn. */
  taken(): void {
    this.isDue = false;
    this.steps = this.held = this.worked = 0;
  }
}

/** The work of the queries of one load, or of one change of a scene. */
export class QueryWork {
  readonly patterns = new PatternAnswers();
  private atoms = 0;
  /** So far. */
  steps = 0;

  /** `turns`: those the page has meanwhile; none: it waits for all of it, and the bound is the lower one. */
  constructor(
    public turns?: QueryTurns,
    private readonly together = MaxTogether,
  ) {}

  /** That of reading a document's queries before anything is made, in one go: past it, each says itself what it is. */
  static ofCheck(): QueryWork {
    return new QueryWork(undefined, MaxHeld);
  }

  /** Steps of a query over a structure of so many atoms. One that `isLight` so far is counted, and never ended. */
  spend(steps: number, atomCount: number, isLight = false): void {
    this.steps += steps;
    if (atomCount > this.atoms) this.atoms = atomCount;
    const perAtom = this.turns ? TogetherWithTurns : TogetherPerAtom;
    if (!isLight && this.steps > this.together + perAtom * this.atoms) throw new TooMuchWork(true);
  }

  /** A selection's text, before it is read. */
  spendText(letters: number, atomCount: number): void {
    this.spend(letters * StepsOfALetter, atomCount);
  }
}

/** How far a change is: so many of its nodes made. */
export interface QueryProgress {
  readonly current: number;
  readonly max: number;
}

const Meters = new WeakMap<Structure, QueryWorkMeter>();

/** One plugin's: the work of the change being made to its scene. */
export class QueryWorkMeter {
  private change: QueryWork | undefined;
  private last = 0;
  private began = 0;
  private shown = 0;
  private spentByFrames = 0;
  /** The next change to begin is a frame of an animation. */
  private frameNext: object | undefined;
  isDisposed = false;
  private readonly turns = new QueryTurns();
  private readonly stops = new Set<() => readonly AbortSignal[]>();
  /** How many nodes the change being made has still to make; who is told how far it is, at each of the page's turns. */
  left?: () => number;
  told?: (progress: QueryProgress) => void;
  private nodes = 0;
  /** The change being made was given up at a query of it: what it made is not whole. */
  isGivenUp = false;

  /** That of the change being made now; none between changes, where each query has its own bound alone. */
  get current(): QueryWork | undefined {
    return this.change;
  }

  /** A change begins (`true`), with a bound of its own, or ends. */
  set(isChanging: boolean, at = now()): void {
    if (this.isDisposed) return;
    this.last = isChanging ? 0 : (this.change?.steps ?? this.last);
    if (isChanging) {
      this.began = at;
      this.isGivenUp = false;
      this.nodes = 0;
      this.turns.taken();
    }
    this.change = isChanging ? new QueryWork(this.frameNext ? undefined : this.turns) : undefined;
    // (one that waits behind the frame is none)
    if (isChanging) this.frameNext = undefined;
  }

  /** The plugin is no more: what is under way ends at its next turn or query, and nothing begins. */
  dispose(): void {
    this.set(false);
    this.isDisposed = true;
  }

  /**
   * `work` makes a frame of an animation, in one change: a picture half made is never shown, so the page has no turn in
   * it. One that waits for another change is made as any: that one, or a load between, keeps its turns and its bound.
   */
  async asFrame<T>(work: () => Promise<T>): Promise<T> {
    if (this.change || this.frameNext) return work();
    const frame = (this.frameNext = {});
    try {
      return await work();
    } finally {
      // (it may have changed nothing, and another be asked for since)
      if (this.frameNext === frame) this.frameNext = undefined;
    }
  }

  /** The change being made ends at its next query once one of `signals()` is aborted; until the returned call. */
  stopsBy(signals: () => readonly AbortSignal[]): () => void {
    this.stops.add(signals);
    return () => void this.stops.delete(signals);
  }

  /** Whether the change being made is to end now. What takes it back has a bound of its own. */
  stopped(): boolean {
    let is = this.isDisposed;
    for (const signals of this.stops) is ||= signals().some((s) => s.aborted);
    if (is && !this.isGivenUp) {
      this.isGivenUp = true;
      if (this.change) this.change = new QueryWork(this.change.turns);
    }
    return is;
  }

  /** The page has its turn; the change ends here where it was stopped meanwhile. */
  async turn(ctx: RuntimeContext): Promise<void> {
    this.heardBy(ctx);
    const left = this.left?.() ?? 0;
    this.nodes = Math.max(this.nodes, left);
    const progress = { current: this.nodes - left, max: this.nodes };
    if (left) this.told?.(progress);
    await ctx.update({ message: 'Building', ...progress });
    this.turns.taken();
    this.throwIfStopped();
  }

  /** A task run with nobody to hear it (`isSynchronous`) gives the page no turn: its change is one without. */
  private heardBy(ctx: RuntimeContext): void {
    if (ctx.isSynchronous && this.change) this.change.turns = undefined;
  }

  private throwIfStopped(): void {
    if (this.stopped()) throw Task.Aborted('');
  }

  /** What the parts of `make` give, within a task, after a change too: the page has its turn wherever one is due. */
  async runIn<T>(ctx: RuntimeContext, make: (turns: QueryTurns | undefined) => Generator<void, T, void>): Promise<T> {
    this.throwIfStopped();
    this.heardBy(ctx);
    const own = ctx.isSynchronous ? undefined : this.turns;
    return this.goOn(ctx, make(this.change ? this.change.turns : own));
  }

  private async goOn<T>(ctx: RuntimeContext, parts: Generator<void, T, void>): Promise<T> {
    try {
      for (;;) {
        const part = this.turns.time(() => parts.next());
        if (part.done) return part.value;
        await this.turn(ctx);
      }
    } finally {
      parts.return(undefined as never);
    }
  }

  /** What the parts of `make` give: at once, or, where a turn is due before they end, as a task that goes on with them. */
  run<T>(make: (turns: QueryTurns | undefined) => Generator<void, T, void>): T | Task<T> {
    this.throwIfStopped();
    const parts = make(this.change?.turns);
    const part = this.turns.time(() => parts.next());
    if (part.done) return part.value;
    return Task.create('Query', async (ctx) => {
      try {
        await this.turn(ctx);
      } catch (e) {
        parts.return(undefined as never);
        throw e;
      }
      return this.goOn(ctx, parts);
    });
  }

  /** From now `structure`, and what is made of it, is of this plugin. */
  owns(structure: Structure): void {
    Meters.set(structure.root, this);
  }

  /** The frames play from now on. */
  playing(): void {
    this.spentByFrames = 0;
    this.shown = this.began;
  }

  /**
   * The change just made was a frame of an animation, shown at `at` (ms): whether the next may follow. The frames share
   * the bound of a second, which comes back with the time the page had between them: each alone could take all of it.
   */
  frameShown(at = now()): boolean {
    const free = Math.max(0, this.began - this.shown) / 1000;
    this.shown = at;
    this.spentByFrames = Math.max(0, this.spentByFrames - free * MaxOfASecond) + this.last;
    return this.spentByFrames <= MaxOfASecond;
  }
}

/** The work a query over `structure` is part of: its plugin's, while its scene is being changed. */
export const queryWorkOf = (structure: Structure): QueryWork | undefined => Meters.get(structure.root)?.current;
/** Its plugin's meter, while its scene is being changed, or once it is disposed of: for what gives way itself (`QueryWorkMeter.runIn`). */
export function queryMeterOf(structure: Structure): QueryWorkMeter | undefined {
  const meter = Meters.get(structure.root);
  return meter && (meter.current || meter.isDisposed) ? meter : undefined;
}
