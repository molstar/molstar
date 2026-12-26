/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { type Structure, StructureElement, type Unit } from '../structure.js';
import { PatternAnswers, type QueryTurns, type QueryWork, TooMuchWork } from './query-work.js';
import { now } from '@molstar/core/util/now';
import { BondType } from '../model/types.js';
import type { StructureSelection } from './selection.js';
import { defaultBondTest } from './queries/internal.js';

/** About 0.15 s, and what a part of a large structure takes, ten times. */
const MaxSteps = 10_000_000;
const StepsPerAtom = 150;
/** A query of so few steps, and one for four atoms, is run however much the others of its load took. */
const LightSteps = 20_000;
/** Calls are counted in fours of a step, and spent so many at a time. */
const CallsAtOnce = 40_000;

export interface QueryContextView {
  readonly element: Readonly<StructureElement.Location>;
  readonly currentStructure: Structure;
}

export class QueryContext implements QueryContextView {
  private currentElementStack: StructureElement.Location[] = [];
  private currentAtomicBondStack: QueryContextBondInfo<Unit.Atomic>[] = [];
  private currentStructureStack: Structure[] = [];
  private inputStructureStack: Structure[] = [];

  private timeCreated = now();
  private readonly maxSteps: number;
  private stepsLeft: number;
  /** The fourths of a step that calls may take until they are spent (`called`). */
  private callsLeft = CallsAtOnce;
  private readonly work: QueryWork | undefined;
  private ownAnswers: PatternAnswers | undefined;
  /** The turns of the page, where this run is one in parts (`StructureQuery.ofParts`). */
  readonly turns: QueryTurns | undefined;

  readonly timeoutMs: number;
  readonly inputStructure: Structure;

  /** Current element */
  readonly element: StructureElement.Location = StructureElement.Location.create(void 0);
  currentStructure: Structure = void 0 as any;

  /** Current bond between atoms */
  readonly atomicBond = new QueryContextBondInfo<Unit.Atomic>();

  /** Supply this from the outside. Used by the internal.generator.current symbol */
  currentSelection: StructureSelection | undefined = void 0;

  pushCurrentElement(): StructureElement.Location {
    this.currentElementStack[this.currentElementStack.length] = this.element;
    (this.element as StructureElement.Location) = StructureElement.Location.create(void 0);
    return this.element;
  }

  popCurrentElement() {
    (this.element as StructureElement.Location) = this.currentElementStack.pop()!;
  }

  pushCurrentBond() {
    if (this.atomicBond) this.currentAtomicBondStack.push(this.atomicBond);
    (this.atomicBond as QueryContextBondInfo<Unit.Atomic>) = new QueryContextBondInfo();
    return this.atomicBond;
  }

  popCurrentBond() {
    if (this.currentAtomicBondStack.length > 0) {
      (this.atomicBond as QueryContextBondInfo<Unit.Atomic>) = this.currentAtomicBondStack.pop()!;
    } else {
      (this.atomicBond as any) = void 0;
    }
  }

  pushCurrentStructure() {
    if (this.currentStructure) this.currentStructureStack.push(this.currentStructure);
  }

  popCurrentStructure() {
    if (this.currentStructureStack.length) (this.currentStructure as Structure) = this.currentStructureStack.pop()!;
    else (this.currentStructure as Structure) = void 0 as any;
  }

  pushInputStructure(structure: Structure) {
    this.inputStructureStack.push(this.inputStructure);
    (this.inputStructure as any) = structure;
  }

  popInputStructure() {
    if (this.inputStructureStack.length === 0) throw new Error('Must push before pop.');
    (this.inputStructure as any) = this.inputStructureStack.pop();
  }

  throwIfTimedOut() {
    if (this.timeoutMs === 0) return;
    if (now() - this.timeCreated > this.timeoutMs) {
      throw new Error(`The query took too long to execute (> ${this.timeoutMs / 1000}s).`);
    }
  }

  /**
   * The work of this run, in steps (`query-work.ts`): past its bound, or that of its load, the query ends. The bound is
   * what a page can wait for, and a part of what the query takes anyway for so many atoms.
   */
  spend(steps: number) {
    this.foresee(steps);
    this.turns?.tick(steps);
  }

  /** `steps` of a loop were done that nothing counted: whether the page is due its turn. A run out of time ends. */
  isDue(steps: number): boolean {
    this.throwIfTimedOut();
    return this.turns !== undefined && this.turns.tick(steps);
  }

  /** As `spend`, of what is yet to be done, or was just now by what tells the page's turns itself. */
  foresee(steps: number) {
    this.stepsLeft -= steps;
    if (this.stepsLeft < 0) throw new TooMuchWork(false);
    const { elementCount } = this.inputStructure;
    const isLight = this.maxSteps - this.stepsLeft <= LightSteps + elementCount / 4;
    this.work?.spend(steps, elementCount, isLight);
  }

  /** A symbol was called: `fourths` of a step. */
  called(fourths: number) {
    if ((this.callsLeft -= fourths) < 0) {
      this.callsLeft += CallsAtOnce;
      this.spend(CallsAtOnce / 4);
    }
  }

  /** Ends the query now where the calls it will make at the least are past what it has left. */
  expectCalls(fourths: number) {
    if (fourths / 4 > this.stepsLeft) throw new TooMuchWork(false);
  }

  /** The patterns read, with their answers: those of the load, where it is part of one. */
  get answers(): PatternAnswers {
    return this.work?.patterns ?? (this.ownAnswers ??= new PatternAnswers());
  }

  tryGetCurrentSelection() {
    if (!this.currentSelection) throw new Error('The current selection is not assigned.');
    return this.currentSelection;
  }

  constructor(structure: Structure, options?: QueryContextOptions) {
    this.inputStructure = structure;
    this.timeoutMs = (options && options.timeoutMs) || 0;
    this.currentSelection = options && options.currentSelection;
    this.maxSteps = options?.maxSteps ?? MaxSteps + StepsPerAtom * structure.elementCount;
    this.stepsLeft = this.maxSteps;
    this.work = options?.work;
    this.turns = options?.turns;
  }
}

export interface QueryContextOptions {
  timeoutMs?: number;
  currentSelection?: StructureSelection;
  /** The bound of `spend`; else by the size of the structure. */
  maxSteps?: number;
  /** The load, or the change of a scene, it is part of: its queries have one bound together. */
  work?: QueryWork;
  /** Of a run in parts: when it is to make room for the page. */
  turns?: QueryTurns;
}

export interface QueryPredicate {
  /** The calls it makes at the least, in fourths of a step, where they are known (`QueryContext.called`). */
  readonly least?: number;
  /** It says the same of all the atoms of a chain or of a residue. */
  readonly over?: 'chain' | 'residue';
  (ctx: QueryContext): boolean;
}
export interface QueryFn<T = any> {
  (ctx: QueryContext): T;
}

class QueryContextBondInfo<U extends Unit = Unit> {
  a: StructureElement.Location<U> = StructureElement.Location.create(void 0);
  aIndex: StructureElement.UnitIndex = 0 as StructureElement.UnitIndex;
  b: StructureElement.Location<U> = StructureElement.Location.create(void 0);
  bIndex: StructureElement.UnitIndex = 0 as StructureElement.UnitIndex;
  type: BondType = BondType.Flag.None;
  order: number = 0;
  key: number = -1;

  private testFn: QueryPredicate = defaultBondTest;

  setStructure(s: Structure) {
    this.a.structure = s;
    this.b.structure = s;
  }

  setTestFn(fn?: QueryPredicate) {
    this.testFn = fn || defaultBondTest;
  }

  test(ctx: QueryContext, trySwap: boolean) {
    if (this.testFn(ctx)) return true;
    if (trySwap) {
      this.swap();
      return this.testFn(ctx);
    }
    return false;
  }

  private swap() {
    // const sA = this.a.structure;
    // this.a.structure = this.b.structure;
    // this.b.structure = sA;

    const idxA = this.aIndex;
    this.aIndex = this.bIndex;
    this.bIndex = idxA;

    const unitA = this.a.unit;
    this.a.unit = this.b.unit;
    this.b.unit = unitA;

    const eA = this.a.element;
    this.a.element = this.b.element;
    this.b.element = eA;
  }

  get length() {
    return StructureElement.Location.distance(this.a, this.b);
  }
}
