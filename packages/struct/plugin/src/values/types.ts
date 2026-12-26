/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a value of the scene is (plugin › Values): one thing a person changes, by the name of what has it and a word for
// it (`plugin.value('density', 'isovalue')`), and what a feature or an extension says to add a word.

import type { ReadonlyState } from '@molstar/core/reactive';
import type { TxField, TxSpec } from '@molstar/ui/commands/transactions';
import type { SceneNode, SceneNodeKind } from '../models/scene-types.js';

/**
 * The words, each with what it reads as, what it takes and its options. An extension adds its own:
 * `declare module '@molstar/struct-plugin/values/types' { interface StructValues { … } }`, and `values` in its feature.
 */
export interface StructValues {}

/** What a word says of itself in `StructValues`. */
export interface ValueShape {
  /** What it reads as, and a control hands back. */
  readonly value: unknown;
  /** What `set` takes. */
  readonly takes: unknown;
  readonly options?: object;
}

export type StructValueId = keyof StructValues;
type Of<K extends StructValueId, P extends keyof ValueShape> = StructValues[K] extends ValueShape
  ? StructValues[K][P]
  : never;
export type ValueOf<K extends StructValueId> = Of<K, 'value'>;
export type ValueTakes<K extends StructValueId> = Of<K, 'takes'>;
export type ValueOptions<K extends StructValueId> = StructValues[K] extends { options: infer O } ? O : {};

/** What a number may be, for a slider. */
export interface ValueLimits {
  readonly min: number;
  readonly max: number;
  readonly step: number;
}

/** How a control draws a value. */
export type ValueKind = 'number' | 'color' | 'boolean' | 'choice';

/** One of the things a value may be. */
export interface ValueChoice {
  readonly value: string;
  readonly label: string;
  readonly group?: string;
}

/**
 * `absent`: nothing there has it now (`message` why), and it is followed when it comes; `busy`: what was let go of is
 * on its way; `failed`: the last change did not come about or cannot be, and
 * what was there shows (`message` why).
 */
export type ValueStatus = 'absent' | 'ready' | 'busy' | 'failed';

export type ValueOutcome =
  | { readonly ok: true }
  | { readonly ok: false; readonly code: string; readonly message: string };

/**
 * A value of the scene, followed: one with the panel's own row of it (one undo step a change, shown in both at once). A
 * number's control of `@molstar/ui` takes it as it is (a `TxField`); a page's own element, `onChange` and `commit`.
 */
export interface StructValue<T = unknown, A = T> extends Omit<TxField<T | undefined>, 'onChange'> {
  readonly kind: ValueKind;
  /** What a form calls it: "Isovalue". */
  readonly label: string;
  /** What a number is counted in, where that has a sign: `σ`. */
  readonly unit: string | undefined;
  /** Now, a change on its way included; undefined: absent, or no one value (`message`: colored by a theme, its pictures differ). */
  readonly value: ReadonlyState<T | undefined>;
  /** What a number may be: a slider's ends; 0 to 1 until it is there (`subscribe`). */
  readonly limits: ReadonlyState<ValueLimits>;
  /** What a choice may be; empty until they are read. */
  readonly choices: ReadonlyState<readonly ValueChoice[]>;
  readonly status: ReadonlyState<ValueStatus>;
  /** In a sentence: why it is absent or failed, or what to know of the value. */
  readonly message: ReadonlyState<string | undefined>;
  /** What has it, as the Scene panel names it ("Ligand"). */
  readonly of: ReadonlyState<string | undefined>;
  /** One change, one step; never rejects. A number past the limits is taken to them. */
  set(value: A): Promise<ValueOutcome>;
  /**
   * While a control moves (an element's `input`): the scene follows, and `commit` makes one step of it all. What it
   * cannot be is said in `message`, and by `commit`.
   */
  onChange(value: T | A | undefined): void;
  /** The control is let go of (an element's `change`). */
  commit(): Promise<ValueOutcome>;
  /** What the control changed since it was taken, put back. */
  cancel(): void;
  /** The same for a control of `@molstar/ui`. */
  readonly gesture: TxField<T>['gesture'];
  /** Follows nothing more: `absent`. The scene stays as it is. */
  dispose(): void;
}

/** What a word reads and writes of what it is bound to. */
export interface ValueSource<T = unknown, A = T, P = any> {
  /** The edit: its key the one the panel's row has. */
  readonly spec: TxSpec<P>;
  /** Moves `read`, `limits` and `note` beside the edit itself (a map's statistics). */
  readonly follows?: ReadonlyState<unknown>;
  /** The keys of the others of a joined one: another there, and it is bound again. */
  readonly keys?: string;
  /** Asked for once, as it is bound. */
  choices?(): ReadonlyState<readonly ValueChoice[]>;
  read(now: P): T | undefined;
  /** What was asked, over what is there; a sentence for what is no such value. */
  write(asked: A, now: P): { readonly value: P } | { readonly refused: string };
  limits?(now: P): ValueLimits | undefined;
  /** What to know of what is there ("Colored by chain"). */
  note?(now: P): string | undefined;
}

/** A word, said by a feature (`StructFeature.values`). Two may say one word, each of its own nodes. */
export interface StructValueWord<T = any, A = any> {
  readonly id: string;
  /** With its article, for a sentence: "an isovalue". */
  readonly title: string;
  /** What a form calls it: "Isovalue". */
  readonly label: string;
  readonly kind: ValueKind;
  /** What a number is counted in, by the options. */
  unit?(options: Readonly<Record<string, unknown>>): string | undefined;
  /** What else it is called: said back with the word itself, never taken. */
  readonly aliases?: readonly string[];
  /** Names that mean the one thing that has it, where nothing bears them: "density", "map". */
  readonly names?: readonly string[];
  /** The nodes of this kind have it as one, of all they hold: a component's color. */
  readonly joins?: SceneNodeKind;
  /** Refuses options that are none of its own: the sentence. */
  checkOptions?(options: Readonly<Record<string, unknown>>): string | undefined;
  /** Whether the node has it itself. */
  has(node: SceneNode): boolean;
  /** `nodes`: one, or those joined. */
  source(nodes: readonly SceneNode[], options: Readonly<Record<string, unknown>>): ValueSource<T, A>;
}
