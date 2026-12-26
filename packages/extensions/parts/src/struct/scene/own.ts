/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The parts a page defined itself (`_spec` §10, `definePart`): each made once for its value and its structure, taken away
// when it is no longer said, and never more than its own fault. Somebody else's code: it may fail, forget what it made,
// or never end, and nobody waits for it but the page that said it.

import { importWords, type StructPlugin } from '@molstar/struct-plugin';
import {
  type CellChange,
  changesSince,
  isSameScene,
  markScene,
  putBack,
  returnToMark,
  type SceneMark,
  unrecorded,
} from '@molstar/struct-plugin/extension';
import type { ViewIssue } from '@molstar/struct-plugin/mvs';
import { isPlace, type Made, type PartContext, type PartDefinition, type StructureInfo } from '../parts.js';
import { isSame } from './layout.js';
import type { Places } from './places.js';
import { firstLine } from './write.js';

/** One that is said now. */
export interface OwnPart {
  readonly of: PartDefinition<never>;
  readonly value: unknown;
  readonly structure: StructureInfo;
  readonly places: Pick<Places, 'target'>;
}

const Failed = 'struct.parts.own-failed';
const Stopped = Symbol('stopped');
type Run = PartContext['run'];

/** What a page's code did in the scene: each of its commands told apart from everybody else's between them. */
class Doing {
  /** The scene before the first and after the last; `isAlone`: nobody else changed it between them. */
  #before: SceneMark | undefined;
  #after: SceneMark | undefined;
  #isAlone = true;
  readonly made = new Set<string>();
  /** What was there before and is changed, the last first. */
  #changed: readonly CellChange[] = [];
  failure: string | undefined;
  /** Nothing more is run: it was taken away. */
  isOver = false;

  constructor(
    private readonly plugin: StructPlugin,
    private readonly name: string,
    private readonly origin: 'host' | 'url',
    private readonly signal: AbortSignal,
    private readonly places: Pick<Places, 'target'>,
  ) {}

  /** One command, the scene its own for as long as it runs: a `make` that takes long holds nobody else's. */
  readonly run = (async (id: string, args: object, options?: object) => {
    if (this.isOver) throw new Error(`${this.name}(…) was taken away: nothing more is run for it`);
    let result: unknown;
    let did: readonly [SceneMark, SceneMark] | undefined;
    const { origin, plugin } = this;
    const signal = this.isMade ? undefined : this.signal;
    const r = await plugin.commands.group(
      this.name,
      async (scope) => {
        const before = markScene(plugin);
        result = await (scope.run as (...a: unknown[]) => Promise<unknown>)(id, this.#placed(args), options);
        did = [before, markScene(plugin)];
      },
      undefined,
      unrecorded({ origin, ...(signal ? { signal } : {}) }),
    );
    if (r.ok && did) this.#keep(...did);
    else if (!r.ok) this.failure ??= r.message;
    return result ?? r;
  }) as unknown as Run;
  /** A page's places among a command's args as the targets it takes. */
  #placed(args: object | undefined): object | undefined {
    if (!args) return args;
    const placed = (v: unknown): unknown => {
      if (isPlace(v)) return this.places.target(v);
      const { structures, select } = (v && typeof v === 'object' ? v : {}) as Record<string, unknown>;
      return isPlace(select) ? { ...this.places.target(select), ...(structures ? { structures } : {}) } : v;
    };
    return Object.fromEntries(
      Object.entries(args).map(([k, v]) => [k, k === 'target' && Array.isArray(v) ? this.places.target(v) : placed(v)]),
    );
  }

  /** Its `make` is through: what runs from then on is stopped by nothing but its end. */
  isMade = false;

  #keep(before: SceneMark, after: SceneMark) {
    if (this.#after && !isSameScene(this.#after, before)) this.#isAlone = false;
    this.#before ??= before;
    this.#after = after;
    const changes = changesSince(before, after);
    for (const ref of changes.made) this.made.add(ref);
    this.#changed = [...[...changes.changed].reverse(), ...this.#changed];
  }

  get isChanged(): boolean {
    return this.#changed.length > 0;
  }

  /** Whether what it made is there: an undo takes it from under the page. */
  get isThere(): boolean {
    return [...this.made].every((ref) => this.plugin.models.stateTree.has(ref));
  }

  /**
   * What it did and did not take back itself, gone; what it changed in what was there, as before where nobody changed it
   * since. Whether something of that stays.
   */
  async takeBack(): Promise<boolean> {
    this.isOver = true;
    const { plugin, origin } = this;
    const before = this.#before;
    if (!before) return false;
    let isLeft = false;
    const r = await plugin.commands.group(
      this.name,
      async ({ run }) => {
        if (this.#isAlone && isSameScene(this.#after!, markScene(plugin))) {
          await returnToMark(plugin, before);
          return;
        }
        for (const ref of this.made) if (plugin.models.stateTree.has(ref)) await run('state.remove', { ref });
        if (this.#changed.length) isLeft = await putBack(plugin, this.#changed);
      },
      undefined,
      unrecorded({ origin }),
    );
    if (!r.ok) throw new Error(r.message);
    return isLeft;
  }
}

interface MadePart extends OwnPart {
  readonly made: Made;
  readonly doing: Doing;
}

/** `work`, or that it was stopped first: what does not end is not waited for. */
function unless<T>(signal: AbortSignal, work: Promise<T>): Promise<T | typeof Stopped> {
  if (signal.aborted) return Promise.resolve(Stopped);
  return new Promise((done, failed) => {
    signal.addEventListener('abort', () => done(Stopped), { once: true });
    work.then(done, failed);
  });
}

export class OwnParts {
  #made: readonly MadePart[] = [];
  #last: Promise<unknown> = Promise.resolve();

  constructor(
    private readonly plugin: StructPlugin,
    private readonly origin: 'host' | 'url',
  ) {}

  /** What was made of a structure that is made anew: gone with it. */
  forget(refs: ReadonlySet<string>, signal: AbortSignal): Promise<readonly ViewIssue[]> {
    return this.#leave((p) => refs.has(p.structure.ref), signal);
  }

  /**
   * `parts` and no other, after the update before is through; `signal`: another came first. `isRestored`: an undo may
   * have taken what they made, which is made again.
   */
  show(parts: readonly OwnPart[], signal: AbortSignal, isRestored = false): Promise<readonly ViewIssue[]> {
    const shown = this.#last.then(() => this.#show(parts, signal, isRestored));
    this.#last = shown.catch(() => undefined);
    return shown;
  }

  async #show(parts: readonly OwnPart[], signal: AbortSignal, isRestored: boolean): Promise<readonly ViewIssue[]> {
    if (isRestored) await this.#clear();
    const left = this.#made.filter((m) => !isRestored || (m.doing.isThere && !m.doing.isChanged));
    const kept = new Set<MadePart>();
    const isNew = parts.filter((p) => {
      const at = left.findIndex(
        (m) => m.of.make === p.of.make && m.structure.ref === p.structure.ref && isSame(m.value, p.value),
      );
      if (at < 0) return true;
      kept.add(left.splice(at, 1)[0]);
      return false;
    });
    const issues = [...(await this.#leave((p) => !kept.has(p), signal))];
    for (const p of isNew) {
      if (signal.aborted) break;
      const problem = await this.#make(p, signal);
      if (problem) issues.push({ code: Failed, message: `${p.of.name}(…) of ${p.structure.label}: ${problem}` });
    }
    return issues;
  }

  /** What any of them ever made: an undo can bring back that of one the page no longer says. */
  readonly #ever = new Set<string>();

  async #clear(): Promise<void> {
    const held = new Set(this.#made.flatMap(({ doing }) => [...doing.made]));
    const { stateTree } = this.plugin.models;
    const gone = [...this.#ever].filter((ref) => !held.has(ref) && stateTree.has(ref));
    if (!gone.length) return;
    await this.plugin.commands.group(
      'parts',
      async ({ run }) => {
        for (const ref of gone) if (stateTree.has(ref)) await run('state.remove', { ref });
      },
      undefined,
      unrecorded({ origin: this.origin }),
    );
  }

  /** All or nothing: what a failed one made is taken back. Why it failed. */
  async #make(p: OwnPart, signal: AbortSignal): Promise<string | undefined> {
    const doing = new Doing(this.plugin, p.of.name, this.origin, signal, p.places);
    const work = (async () => {
      const made = await p.of.make({ run: doing.run, signal, structure: p.structure }, p.value as never);
      if (!isMade(made)) throw new Error('its make gives back refs, or a function that takes away what it made');
      if (doing.failure !== undefined) throw new Error(doing.failure);
      return made;
    })();
    let made: Made | typeof Stopped;
    try {
      made = await unless(signal, work);
    } catch (e) {
      const why = signal.aborted ? undefined : commandWords(doing.failure ?? firstLine(e));
      const isLeft = await doing.takeBack().catch(() => true);
      return why && isLeft ? `${why}. ${Left}` : why;
    }
    if (made === Stopped) {
      await doing.takeBack().catch(() => undefined);
      // (it comes to its end all the same: what it then says takes away what no command of ours did)
      work.then((late) => typeof late === 'function' && late()).catch(() => undefined);
      return undefined;
    }
    doing.isMade = true;
    for (const ref of doing.made) this.#ever.add(ref);
    for (const ref of typeof made === 'function' || !made ? [] : [made].flat()) this.#ever.add(ref as string);
    this.#made = [...this.#made, { ...p, made, doing }];
    return undefined;
  }

  /** Takes away those that `isGoing`, the last made first; one that cannot be is said, and the next goes. */
  async #leave(isGoing: (p: MadePart) => boolean, signal: AbortSignal): Promise<readonly ViewIssue[]> {
    const going = this.#made.filter(isGoing).reverse();
    this.#made = this.#made.filter((p) => !isGoing(p));
    const issues: ViewIssue[] = [];
    for (const { made, of, structure, doing } of going) {
      try {
        if (typeof made === 'function') await unless(signal, Promise.resolve(made()));
        else for (const ref of made ? [made].flat() : []) doing.made.add(ref as string);
        // (a function says that it took back what it changed)
        const isLeft = await doing.takeBack();
        if (isLeft && typeof made !== 'function') throw new Error(Left);
      } catch (e) {
        const message = `${of.name}(…) of ${structure.label} could not be taken away: ${firstLine(e)}`;
        issues.push({ code: Failed, message });
      }
    }
    return issues;
  }
}

const Left = 'It changed what was there before it, and that stays: let its make give back a function that puts it back';

/** The features a scene's plugin has not that another needs beside it (`depends`). */
export const NeedsToo: Readonly<Record<string, string>> = {
  Measurement: 'Tools',
  Clipping: 'Tools',
  Move: 'Shape, Tools',
};

const Of = [
  ['createMount, MolViewSpec', '@molstar/struct-viewer/mount'],
  ['Parts', '@molstar/parts-extension/parts'],
  ['', '@molstar/struct-plugin/default'],
] as const;

/** What a command's own advice says in a page that has no such option: how this page gets the command. */
export const commandWords = (message: string) =>
  message.replace(/: the feature (\w+) brings it \(.+\)(?:, or use DefaultStructPluginSpec)?\.?/, (_, name: string) => {
    const all = NeedsToo[name] ? `${NeedsToo[name]}, ${name}` : name;
    return `: this page's mount has not the feature ${name}. Make one that has: createMount([Parts, MolViewSpec], { features: [${all}] }), after ${Of.map(([names, from]) => importWords(names || all, from)).join('; ')}`;
  });

const isMade = (v: unknown): v is Made =>
  v === undefined ||
  typeof v === 'string' ||
  typeof v === 'function' ||
  (Array.isArray(v) && v.every((x) => typeof x === 'string'));
