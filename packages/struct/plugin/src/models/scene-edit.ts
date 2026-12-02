/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the scene's commands write into the engine's tree (the truth): a cell's params, its eye, its removal. Each is
// desired state: the same write twice changes nothing and says so (EC-9).

import type { StateObjectCell } from '@molstar/core/state';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { PluginContext } from '@molstar/plugin/context';
import type { CommandResult } from '@molstar/ui/commands/types';
import { codeMessage } from '../reporting/codes.js';
import { type CodedError, codedError } from '../reporting/errors.js';
import type { StructSceneModel } from './scene.js';
import type { Ref, SceneNode, SceneNodeKind } from './scene-types.js';

export const Unchanged = (message: string): CommandResult => ({ changed: false, message });
export const Changed = (message: string): CommandResult => ({ changed: true, undoable: true, message });

/** An optional param (absent keeps what is there), typed as the param it wraps so it fits `PD.Params`. */
export function optional<P extends PD.Any>(p: P): P {
  return PD.Optional(p as PD.Base<unknown>) as unknown as P;
}

export function notFound(what: string, ref: Ref): CodedError {
  return codedError('struct.scene.not-found', `No ${what} '${ref}'`);
}

/** The node `ref` of one of `kinds`, or a `struct.scene.not-found` error. */
export function nodeOf(scene: StructSceneModel, ref: Ref, kinds: readonly SceneNodeKind[], what: string): SceneNode {
  const node = scene.get(ref);
  if (!node || !kinds.includes(node.kind)) throw notFound(what, ref);
  return node;
}

export function cellOf(engine: PluginContext, ref: Ref): StateObjectCell {
  const cell = engine.state.data.cells.get(ref);
  if (!cell) throw notFound('cell', ref);
  return cell;
}

/** Sets a cell's eye (the engine's `isHidden`); false when it already is. */
export function setCellVisible(engine: PluginContext, ref: Ref, visible: boolean): boolean {
  const cell = cellOf(engine, ref);
  if (!cell.state.isHidden === visible) return false;
  engine.state.data.updateCellState(ref, { isHidden: !visible });
  return true;
}

/** Writes a cell's params; false when they are already these. */
export async function updateCellParams(engine: PluginContext, ref: Ref, params: object): Promise<boolean> {
  const cell = cellOf(engine, ref);
  if (sameValue(cell.transform.params, params)) return false;
  await engine.build().to(ref).update(params).commit();
  return true;
}

/**
 * `updateCellParams` for a write that can fail on a property the cell needs (a representation's theme, a component's
 * query): a cell that failed fails the run (`commitChecked`). The other writers (trajectory frames, models and
 * assemblies, volume streaming) keep the unchecked one: a failure there is not a property's.
 */
export async function updateCellParamsChecked(
  engine: PluginContext,
  ref: Ref,
  params: object,
  label?: string,
): Promise<boolean> {
  const cell = cellOf(engine, ref);
  if (sameValue(cell.transform.params, params)) return false;
  await commitChecked(engine, engine.build().to(ref).update(params), { updated: [ref] }, label);
  return true;
}

/** The engines inside a lane run's state transaction (the runner's), counted: the transaction reverts a failure itself. */
const Transactions = new WeakMap<object, number>();
const inTransaction = (engine: object) => (Transactions.get(engine) ?? 0) > 0;

/** Marks `engine` as inside a state transaction while `work` runs (the command runner's: `commitChecked` reads it). */
export async function withTransactionMark<T>(engine: object, work: () => Promise<T>): Promise<T> {
  Transactions.set(engine, (Transactions.get(engine) ?? 0) + 1);
  try {
    return await work();
  } finally {
    Transactions.set(engine, (Transactions.get(engine) ?? 1) - 1);
  }
}

/**
 * Commits `b`, then checks the cells it touched (plugin › Reporting › Errors: a failed cell fails the run): the engine
 * logs a cell that failed (a theme's property fetch that rejected, a visual that threw) and the commit resolves, so
 * the command would end "done". A cell of `updated` or `created` that was fine before and is in error after fails
 * with `struct.properties.failed` ("<label>" failed: its error text; `label` the theme's, else the cell's). Inside a
 * state transaction (a lane run's) that is all: the transaction reverts its updates and history restores its
 * checkpoint. Outside one the commit is undone by hand (updated cells get the params they had when this began, made
 * again; created ones are deleted: `revertOnError` drops the error text with the revert).
 */
export async function commitChecked(
  engine: PluginContext,
  b: { commit(): Promise<unknown> },
  touched: { readonly updated?: readonly Ref[]; readonly created?: readonly Ref[] },
  label?: string,
): Promise<void> {
  const data = engine.state.data;
  const cells = data.cells;
  const refs = [...(touched.updated ?? []), ...(touched.created ?? [])];
  // read as late as there is a hook: after the caller's awaits, as the commit starts
  const old = new Map<Ref, object>();
  const faulty = new Set<Ref>();
  const labels = new Map<Ref, string>();
  for (const ref of refs) {
    const cell = cells.get(ref);
    if (!cell) continue;
    if (cell.status === 'error') faulty.add(ref);
    if (cell.obj?.label) labels.set(ref, cell.obj.label);
    if ((touched.updated ?? []).includes(ref) && cell.transform.params) old.set(ref, cell.transform.params as object);
  }
  await b.commit();
  const failed = refs.filter((r) => cells.get(r)?.status === 'error' && !faulty.has(r));
  if (failed.length === 0) return;
  const first = failed[0];
  const text = (cells.get(first)?.errorText ?? 'a step failed').replace(/^Error: /, '');
  const what = label ?? labels.get(first) ?? cells.get(first)?.transform.transformer.definition.display.name ?? first;
  if (!inTransaction(engine)) {
    const undo = engine.build();
    for (const ref of failed) {
      const params = old.get(ref);
      if (params) undo.to(ref).update(params as never);
      else undo.delete(ref);
    }
    await undo.commit();
  }
  throw codedError('struct.properties.failed', codeMessage('struct.properties.failed', { label: what, message: text }));
}

export async function removeCell(engine: PluginContext, ref: Ref) {
  await engine.build().delete(ref).commit();
}

/** Deep equality of plain params (typed arrays by value). */
export function sameValue(a: unknown, b: unknown): boolean {
  if (Object.is(a, b)) return true;
  if (typeof a !== 'object' || typeof b !== 'object' || !a || !b) return false;
  if (ArrayBuffer.isView(a) || ArrayBuffer.isView(b)) {
    if (!ArrayBuffer.isView(a) || !ArrayBuffer.isView(b)) return false;
    const x = a as unknown as ArrayLike<number>;
    const y = b as unknown as ArrayLike<number>;
    if (x.length !== y.length) return false;
    for (let i = 0; i < x.length; i++) if (x[i] !== y[i]) return false;
    return true;
  }
  if (Array.isArray(a) !== Array.isArray(b)) return false;
  const ka = Object.keys(a);
  const kb = Object.keys(b);
  if (ka.length !== kb.length) return false;
  for (const k of ka)
    if (!sameValue((a as Record<string, unknown>)[k], (b as Record<string, unknown>)[k])) return false;
  return true;
}

/**
 * A cell's params definition as an update of it applies now: its transformer's, built over its parent's object with
 * the engine (themes and types registered since the cell was made among the choices), else the one the cell keeps.
 * Why: a cell's kept definition dates from its last update, so a theme loaded on demand later is not among its
 * choices; checking against it refused valid edits.
 */
export function currentDefinition(engine: PluginContext, ref: Ref): PD.Params | undefined {
  const state = engine.state.data;
  const cell = state.cells.get(ref);
  if (!cell) return undefined;
  const t = cell.transform;
  const parent = state.cells.get(t.parent)?.obj;
  try {
    return t.transformer.definition.params
      ? (t.transformer.definition.params(parent as never, state.globalContext) as PD.Params)
      : cell.params?.definition;
  } catch {
    return cell.params?.definition;
  }
}

/** The codes a path's edit fails with: a path its params lack, a value its definition refuses (the caller's area). */
export interface ParamPathCodes {
  readonly noPath: `struct.${string}`;
  readonly badValue: `struct.${string}`;
}

/**
 * `params` with the value at `path` (dot-separated) replaced (plugin › Scene › Commands): each segment one of the params'
 * own keys (`Object.hasOwn`: never a prototype's), a mapped param's `name` one of its choices, its `params` then the
 * new choice's defaults; the leaf checked against its definition where the cell has one (a number in its range, a
 * select's option, a color, …). Why one helper: every update by path (representations, volumes, particles, an
 * extension's node) refuses the same malformed edits with its own codes.
 */
export function setParamPath(
  params: object,
  definition: PD.Params | undefined,
  path: string,
  value: unknown,
  codes: ParamPathCodes,
): object {
  const keys = path.split('.');
  const noPath = () => codedError(codes.noPath, `No param '${path}'`, undefined, undefined, { path });
  const bad = (why: string) =>
    codedError(codes.badValue, `'${path}' cannot be ${JSON.stringify(value)}: ${why}`, undefined, undefined, { path });
  const go = (obj: Record<string, unknown>, def: PD.Any | PD.Params | undefined, i: number): object => {
    const k = keys[i];
    if (!Object.hasOwn(obj, k)) throw noPath();
    const childDef = childDefinition(def, obj, k);
    if (i === keys.length - 1) {
      const out: Record<string, unknown> = { ...obj, [k]: value };
      const mapped = def && (def as PD.Any).type === 'mapped' ? (def as PD.Mapped<PD.NamedParams>) : undefined;
      if (k === 'name' && mapped) {
        if (!mapped.select.options.some(([v]) => v === value)) throw bad('not one of its choices');
        if (value !== obj.name) {
          const choice = mapped.map(value as string);
          out.params = choice.type === 'group' ? PD.getDefaultValues(choice.params) : choice.defaultValue;
        }
      } else {
        const why = misfit(childDef, value);
        if (why) throw bad(why);
      }
      return out;
    }
    const child = obj[k];
    if (!child || typeof child !== 'object') throw noPath();
    return { ...obj, [k]: go(child as Record<string, unknown>, childDef, i + 1) };
  };
  return go(params as Record<string, unknown>, definition, 0);
}

export function childDefinition(
  def: PD.Any | PD.Params | undefined,
  obj: Record<string, unknown>,
  key: string,
): PD.Any | PD.Params | undefined {
  if (!def) return undefined;
  // a params record has no string `type` (its `type` key, if any, is a param)
  const any = def as PD.Any;
  if (any.type === 'group')
    return Object.hasOwn(any.params, key) ? (any as PD.Group<PD.Params>).params[key] : undefined;
  if (any.type === 'mapped') {
    if (key !== 'params') return undefined;
    const mapped = any as PD.Mapped<PD.NamedParams>;
    return mapped.select.options.some(([v]) => v === obj.name) ? mapped.map(obj.name as string) : undefined;
  }
  if (typeof any.type === 'string') return undefined;
  return Object.hasOwn(def, key) ? (def as PD.Params)[key] : undefined;
}

const isRecord = (v: unknown) => typeof v === 'object' && v !== null && !Array.isArray(v);

/** Why `value` does not fit its definition; undefined when it does (or there is none to judge by). */
function misfit(def: PD.Any | PD.Params | undefined, value: unknown): string | undefined {
  const p = def as PD.Any | undefined;
  if (!p || typeof p.type !== 'string') return undefined;
  switch (p.type) {
    case 'number': {
      if (typeof value !== 'number' || !Number.isFinite(value)) return 'not a number';
      const { min, max } = p as PD.Numeric;
      if ((min !== undefined && value < min) || (max !== undefined && value > max)) return `outside ${min} to ${max}`;
      return undefined;
    }
    case 'boolean':
      return typeof value === 'boolean' ? undefined : 'not true or false';
    case 'text':
      return typeof value === 'string' ? undefined : 'not text';
    case 'color':
      return typeof value === 'number' && Number.isInteger(value) && value >= 0 && value <= 0xffffff
        ? undefined
        : 'not a color';
    case 'select':
      return (p as PD.Select<unknown>).options.some(([v]) => v === value) ? undefined : 'not one of its options';
    case 'multi-select': {
      const options = (p as PD.MultiSelect<string>).options;
      return Array.isArray(value) && value.every((x) => options.some(([v]) => v === x))
        ? undefined
        : 'not a list of its options';
    }
    case 'group':
      return isRecord(value) ? undefined : 'not a group of values';
    case 'mapped':
      return isRecord(value) &&
        (p as PD.Mapped<PD.NamedParams>).select.options.some(([v]) => v === (value as { name?: unknown }).name)
        ? undefined
        : 'not one of its choices';
    default:
      return undefined;
  }
}
