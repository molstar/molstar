/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { deepEqual, isPlainRecord } from '@molstar/core/util/object';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { FieldGesture } from '../components/field/field-binding.js';
import { type Changes, changesOf, paramAt, parsePath, valueAt, withValueAt } from './params-paths.js';

/** What disables a row: the path that was disabled (the row's own, an ancestor's, '' the whole form's) and why. */
export interface DisabledBy {
  readonly path: string;
  readonly reason: string;
}

/**
 * One edit of a value, from its first set to its end, as the form asks it of its host (params §4). A `Transaction` of the
 * command core is one (commands §4.8); a host without commands gives its own.
 */
export interface FormTransaction {
  /** The authoritative value at its begin, the edited one, the authoritative one now. */
  readonly base: unknown;
  readonly value: unknown;
  readonly committed: unknown;
  readonly phase: 'open' | 'committing' | 'settled' | 'failed' | 'cancelled';
  update(value: unknown): void;
  commit(): Promise<FormOutcome>;
  cancel(): Promise<FormOutcome>;
  /** How it ended, whoever ended it. */
  readonly outcome: Promise<FormOutcome>;
}

/** How a form's edit ended; why, when it was refused. */
export interface FormOutcome {
  readonly ok: boolean;
  readonly reason?: string;
}

export interface ParamsFormOptions<P extends PD.Params> {
  /** Called with the new values after each change (apply them, or keep them as a draft). */
  onChange?(values: PD.Values<P>, changed: keyof P & string): void;
  /**
   * The edit this form is a part of (a list item's form in the list's row): a press held here holds it, and a cancel is
   * its to undo. Without `transactions`.
   */
  readonly gesture?: FieldGesture;
  /**
   * The edits as transactions (params §4, ui commands §4.8): `begin(path)` opens one on the value at a path (the area's
   * `edit`, which makes its key, its send and whether it is live). The form opens one per path at a press (`begin`) or
   * one-shot for a set without one, and `load` leaves a path with an open one alone.
   */
  transactions?: { begin(path: string): FormTransaction };
}

/**
 * `next` with every part equal to `prev`'s kept as `prev`'s (structural sharing; params §4): an owner loads a read-back
 * made anew, and a control is told by its value's identity, so only the rows whose values changed render again.
 */
export function keepSame<T>(prev: unknown, next: T): T {
  if (Object.is(prev, next)) return prev as T;
  if (isPlainRecord(prev) && isPlainRecord(next)) {
    const keys = Object.keys(next);
    let same = keys.length === Object.keys(prev).length;
    const out: Record<string, unknown> = {};
    for (const k of keys) {
      out[k] = keepSame(prev[k], next[k]);
      if (out[k] !== prev[k]) same = false;
    }
    return (same ? prev : out) as T;
  }
  return (deepEqual(prev, next) ? prev : next) as T;
}

/** A path held from a press to its release: its transaction, when the form has them. */
interface Hold {
  readonly path: string;
  readonly tx?: FormTransaction;
  /** Without one: the value a cancel sets again: at the press, or what was written elsewhere since. */
  before?: unknown;
  /** The values this press set at its path (as JSON): a load of one of them is the press's own echo. */
  readonly own: Set<string>;
  /** The last value `load` brought for the path while held that was a write from elsewhere (params §4). */
  missed?: { value: unknown };
}

/** A hold still keeps `load` off its path: no transaction (released at `commit`), or one not ended. */
const holding = (h: Hold) => !h.tx || h.tx.phase === 'open' || h.tx.phase === 'committing';

/** Whether `path` is `at` or under it (`group/name`, a case's `mapped:case`). */
const under = (path: string, at: string) =>
  path === at || path.startsWith(`${at}/`) || path.startsWith(`${at}:`) || at === '';

/** Shown always: a field without a `hideIf`. */
const Always: ReadonlyState<boolean> = new State(true);

/**
 * A form over `ParamDefinition` params: the values (one state), a derived state per field (so a control is told only
 * when its own value changes), and edits. Shared by inspectors, settings, dialogs and command forms with complex
 * arguments.
 */
export class ParamsFormModel<P extends PD.Params = PD.Params> {
  readonly #values: State<PD.Values<P>>;
  readonly #defaults: PD.Values<P>;
  readonly #fields = new Map<string, ReadonlyState<unknown>>();
  readonly #visible = new Map<string, ReadonlyState<boolean>>();
  readonly #folds = new Map<string, State<boolean>>();
  readonly #errors = new State<Readonly<Record<string, string>>>({});
  /** The paths whose edit is on its way (its transaction released, not ended). */
  readonly #sending = new State<readonly { readonly path: string }[]>([]);
  readonly #sendingAt = new Map<string, ReadonlyState<boolean>>();
  readonly #fieldErrors = new Map<string, ReadonlyState<string | undefined>>();
  readonly #disabled = new State<Readonly<Record<string, string>>>({});
  readonly #disabledBy = new Map<string, ReadonlyState<DisabledBy | undefined>>();
  readonly #notes = new State<Readonly<Record<string, string>>>({});
  readonly #noteAt = new Map<string, ReadonlyState<string | undefined>>();
  readonly #choicesDisabled = new State<ReadonlyMap<string, ReadonlyMap<unknown, string>>>(new Map());
  readonly #choicesDisabledAt = new Map<string, ReadonlyState<ReadonlyMap<unknown, string> | undefined>>();
  readonly #pages = new State<readonly string[]>([]);
  #changes?: ReadonlyState<Changes>;
  readonly #changed = new Map<string, ReadonlyState<boolean>>();
  readonly #changedCount = new Map<string, ReadonlyState<number>>();
  readonly #holds = new Map<string, Hold>();
  readonly #gestures = new Map<string, FieldGesture>();

  constructor(
    readonly params: P,
    values: PD.Values<P> = PD.getDefaultValues(params),
    readonly options: ParamsFormOptions<P> = {},
  ) {
    this.#defaults = PD.getDefaultValues(params);
    // By identity: each edit makes a new record, and an equal copy loaded from elsewhere is a change to show.
    this.#values = new State<PD.Values<P>>({ ...this.#defaults, ...values }, Object.is);
  }

  get values(): ReadonlyState<PD.Values<P>> {
    return this.#values.asReadonly;
  }

  /** The value of one field, told when it changes (by identity). Cached per field. */
  field<K extends keyof P & string>(name: K): ReadonlyState<PD.Values<P>[K]> {
    let field = this.#fields.get(name);
    if (!field) {
      field = derive(this.#values, (v) => v[name]);
      this.#fields.set(name, field);
    }
    return field as ReadonlyState<PD.Values<P>[K]>;
  }

  /** Is the field shown now (its `hideIf` on the current values)? A constant `true` for a field without one. Cached. */
  visible(name: keyof P & string): ReadonlyState<boolean> {
    let visible = this.#visible.get(name);
    if (!visible) {
      const hideIf = this.params[name].hideIf;
      visible = hideIf ? derive(this.#values, (v) => !hideIf(v)) : Always;
      this.#visible.set(name, visible);
    }
    return visible;
  }

  set<K extends keyof P & string>(name: K, value: PD.Values<P>[K]): void {
    const current = this.#values.value;
    if (Object.is(current[name], value) || this.#spent(name)) return;
    const next = { ...current, [name]: value } as PD.Values<P>;
    this.#values.set(next);
    this.#edited(name, next);
    this.options.onChange?.(next, name);
  }

  /**
   * Replaces the values (e.g. the authoritative ones after an update elsewhere), without reporting a change (params §4):
   * a path held by a press keeps the value being edited, and the parts equal to the current ones stay theirs
   * (`keepSame`), so a row is told only when its own value changed.
   */
  load(values: PD.Values<P>): void {
    const current = this.#values.value;
    let next = { ...this.#defaults, ...values } as PD.Values<P>;
    for (const h of this.#holds.values()) {
      if (!holding(h)) continue;
      const steps = parsePath(h.path);
      // the owner's value at a held path: neither the press's base nor one of its own sends is a write from elsewhere
      const owned = valueAt(next, steps);
      const key = JSON.stringify(owned);
      if (h.own.has(key)) h.missed = undefined;
      else if (key !== JSON.stringify(h.tx ? h.tx.base : h.before)) {
        h.missed = { value: owned };
        if (!h.tx) h.before = owned;
      }
      next = steps.length ? withValueAt(next, steps, valueAt(current, steps)) : current;
    }
    this.#values.set(keepSame(current, next));
  }

  // --- The edit's phase (params §4) ------------------------------------------------------------------

  /**
   * A press on the row at `path` (a slider's pointerdown, a checklist's open): its edit is one transaction (with
   * `transactions`) until `commit` or `cancel`, and `load` leaves the path alone meanwhile. Again while held: nothing.
   */
  begin(path: string): void {
    const held = this.#holds.get(path);
    if (held && holding(held) && held.tx?.phase !== 'committing') return;
    const tx = this.options.transactions?.begin(path);
    const hold: Hold = {
      path,
      own: new Set<string>(),
      ...(tx ? { tx } : { before: valueAt(this.#values.value, parsePath(path)) }),
    };
    this.#holds.set(path, hold);
    if (!tx) {
      this.options.gesture?.begin();
      return;
    }
    this.setError(path, undefined);
    // however it ends (a release, Escape, a send refused mid-drag, Undo): a rollback shown at once
    void tx.outcome.then((o) => this.#ended(path, tx, o, hold));
  }

  /** The release: the edit's transaction commits (validated, sent, one step); a refusal is the field's error. */
  commit(path: string): void {
    this.#release(path, (tx) => tx.commit());
  }

  /**
   * Escape, a lost pointer, the row gone: the edit's transaction is cancelled (what it sent put back); without one, the
   * value at the press is set again, a change told as any (`onChange`).
   */
  cancel(path: string): void {
    const held = this.#holds.get(path);
    if (held && !held.tx) {
      const { gesture } = this.options;
      if (gesture) {
        // (let go first: the value put back comes as a load)
        this.#holds.delete(path);
        gesture.cancel();
        return;
      }
      // (still held: put back, not an edit of its own)
      this.setAt(path, held.before);
      this.#holds.delete(path);
      return;
    }
    this.#release(path, (tx) => tx.cancel());
  }

  /** The phase of the row at `path` as a binding's gesture (field §3). Cached per path. */
  gesture(path: string): FieldGesture {
    let g = this.#gestures.get(path);
    if (!g) {
      g = { begin: () => this.begin(path), commit: () => this.commit(path), cancel: () => this.cancel(path) };
      this.#gestures.set(path, g);
    }
    return g;
  }

  /** Whether the row at `path` is held by a press now (its edit's transaction open or committing). */
  held(path: string): boolean {
    for (const h of this.#holds.values()) if (holding(h) && under(path, h.path)) return true;
    return false;
  }

  #release(path: string, end: (tx: FormTransaction) => Promise<FormOutcome>): void {
    const h = this.#holds.get(path);
    if (!h) return;
    if (!h.tx) {
      this.#holds.delete(path);
      // written elsewhere after the press's last value: the owner has that one
      if (h.missed) {
        const steps = parsePath(path);
        const now = this.#values.value;
        this.#values.set(withValueAt(now, steps, keepSame(valueAt(now, steps), h.missed.value)));
      }
      this.options.gesture?.commit();
      return;
    }
    this.#onItsWay(path, h.tx);
    void end(h.tx).then(() => {
      if (this.#holds.get(path) === h) this.#holds.delete(path);
    });
  }

  /**
   * A transaction ended (params §4): a rollback (failed, cancelled) shows the authoritative value (`committed`), a
   * failure the field's error. A settle keeps what was sent: the read-back is the owner's next `load`, which may land
   * late (an async read); only a write from elsewhere that the owner loaded while the row was held (`missed`: not the
   * press's base nor one of its sends) is shown now, since the owner loads nothing new for it.
   */
  #ended(path: string, tx: FormTransaction, o: FormOutcome, hold?: Hold): void {
    if (this.held(path)) return;
    if (!o.ok && tx.phase === 'failed') this.setError(path, o.reason);
    const steps = parsePath(path);
    const current = this.#values.value;
    let shown = tx.committed;
    if (o.ok) {
      // only while the row still shows this transaction's value (a newer edit of the row is its own)
      if (!hold?.missed || !sameJson(valueAt(current, steps), tx.value)) return;
      shown = hold.missed.value;
    }
    const next = withValueAt(current, steps, keepSame(valueAt(current, steps), shown));
    if (next !== current) this.#values.set(next);
  }

  #onItsWay(path: string, tx: FormTransaction): void {
    const one = { path };
    this.#sending.set([...this.#sending.value, one]);
    void tx.outcome.then(() => this.#sending.set(this.#sending.value.filter((x) => x !== one)));
  }

  /** Whether the edit of the row at `path` is on its way: released, and not ended (action §5). Cached per path. */
  sending(path: string): ReadonlyState<boolean> {
    let at = this.#sendingAt.get(path);
    if (!at) this.#sendingAt.set(path, (at = derive(this.#sending, (all) => all.some((x) => x.path === path))));
    return at;
  }

  /** The press held over `path` (its transaction, open or ended: released only by the release). */
  #holdOver(path: string): Hold | undefined {
    let hold: Hold | undefined;
    for (const h of this.#holds.values()) if (under(path, h.path)) hold = h;
    return hold;
  }

  /**
   * A set under a press whose transaction ended before the release (a send refused, Undo): ignored until the release
   * (params §4), so a drag's later frames never become edits of their own.
   */
  #spent(path: string): boolean {
    const tx = this.#holdOver(path)?.tx;
    return !!tx && tx.phase !== 'open';
  }

  /** An edit at `path`: the held transaction over it takes the value at its own path, else a one-shot one. */
  #edited(path: string, next: PD.Values<P>): void {
    const hold = this.#holdOver(path);
    if (hold) {
      const value = valueAt(next, parsePath(hold.path));
      hold.own.add(JSON.stringify(value));
      // what was written elsewhere before it is written over
      hold.missed = undefined;
      hold.tx?.update(value);
      return;
    }
    const tx = this.options.transactions?.begin(path);
    if (!tx) return;
    this.setError(path, undefined);
    tx.update(valueAt(next, parsePath(path)));
    this.#onItsWay(path, tx);
    void tx.commit().then((o) => this.#ended(path, tx, o));
  }

  /** Back to the params' defaults (reported as a change of every field that differed). */
  reset(): void {
    const current = this.#values.value;
    const next = { ...this.#defaults };
    this.#values.set(next);
    for (const name of Object.keys(this.params)) {
      if (!PD.isParamEqual(this.params[name], current[name], next[name])) {
        this.options.onChange?.(next, name as keyof P & string);
      }
    }
  }

  /**
   * What differs from the params' defaults (computed once a form reads it, again by each edit): the paths of the params
   * (`group/name`, a mapped case's `mapped:case/name`) and of every row that holds one.
   */
  get changes(): ReadonlyState<Changes> {
    return (this.#changes ??= derive(this.#values, (v) => changesOf(this.params, v, this.#defaults)));
  }

  /** Whether the row at a path holds a value that differs from the default, told when that flips. Cached per path. */
  isChanged(path: string): ReadonlyState<boolean> {
    let changed = this.#changed.get(path);
    if (!changed) {
      changed = derive(this.changes, (c) => c.rows.has(path));
      this.#changed.set(path, changed);
    }
    return changed;
  }

  /** How many params differ from the default under a path ('' for the whole form), told when it changes. Cached. */
  changedCount(path = ''): ReadonlyState<number> {
    let count = this.#changedCount.get(path);
    if (!count) {
      const prefix = path ? `${path}/` : '';
      count = derive(this.changes, (c) => {
        let n = 0;
        for (const l of c.leaves) if (l === path || l.startsWith(prefix) || l.startsWith(`${path}:`)) n++;
        return path ? n : c.leaves.length;
      });
      this.#changedCount.set(path, count);
    }
    return count;
  }

  /** The param at a path of the form (a row's `group/name`), undefined when it leads nowhere. */
  param(path: string): PD.Any | undefined {
    return paramAt(this.params, parsePath(path));
  }

  /** The value at a path, told when it changes (by identity). */
  valueOf(path: string): ReadonlyState<unknown> {
    const steps = parsePath(path);
    return derive(this.#values, (v) => valueAt(v, steps));
  }

  /** Sets the value at a path (a group's: all of it), as an edit (`onChange`, with the top-level field). */
  setAt(path: string, value: unknown): void {
    const steps = parsePath(path);
    if (!steps.length || this.#spent(path)) return;
    const current = this.#values.value;
    const param = paramAt(this.params, steps);
    if (!param || PD.isParamEqual(param, valueAt(current, steps), value)) return;
    const next = withValueAt(current, steps, value);
    // A path into a case that is not the current one leads nowhere: nothing is written, nothing reported.
    if (next === current) return;
    this.#values.set(next);
    this.#edited(path, next);
    this.options.onChange?.(next, steps[0].name as keyof P & string);
  }

  /**
   * Puts the value at a path back to its default (a group's: all of it), as an edit (`onChange`); in a mapped value's
   * case that is not the default one, where the form's defaults hold nothing, to its param's own.
   */
  useDefault(path: string): void {
    const steps = parsePath(path);
    this.setAt(path, valueAt(this.#defaults, steps) ?? paramAt(this.params, steps)?.defaultValue);
  }

  /**
   * The groups open as pages, outermost first (EC-251): past two levels of nesting a group is not folded in place but
   * opens as a page of the form with a way back. Empty while the form shows its own rows.
   */
  get pages(): ReadonlyState<readonly string[]> {
    return this.#pages.asReadonly;
  }

  /** Opens the group at a path as a page (on top of the open ones). */
  openPage(path: string): void {
    if (this.#pages.value.at(-1) !== path) this.#pages.set([...this.#pages.value, path]);
  }

  /** Back one page (to the form's rows from the first). */
  back(): void {
    if (this.#pages.value.length) this.#pages.set(this.#pages.value.slice(0, -1));
  }

  /**
   * Disables the form ('' as the path) or a field or group (its path) for a reason, or enables it again (`undefined`
   * or empty): the form draws its controls disabled and says the reason, readable by assistive tech. Rows under a
   * disabled group are disabled with it.
   */
  disable(path: string, reason: string | undefined): void {
    const current = this.#disabled.value;
    if ((current[path] ?? '') === (reason ?? '')) return;
    const next = { ...current };
    if (reason) next[path] = reason;
    else delete next[path];
    this.#disabled.set(next);
  }

  /** What disables the row at a path (its own reason, else the nearest ancestor's, else the form's), told when it changes. */
  disabledBy(path: string): ReadonlyState<DisabledBy | undefined> {
    let by = this.#disabledBy.get(path);
    if (!by) {
      by = derive(
        this.#disabled,
        (d): DisabledBy | undefined => {
          for (let p = path; ; p = p.slice(0, Math.max(p.lastIndexOf('/'), p.lastIndexOf(':')))) {
            if (d[p]) return { path: p, reason: d[p] };
            if (!p) return undefined;
          }
        },
        (a, b) => a?.path === b?.path && a?.reason === b?.reason,
      );
      this.#disabledBy.set(path, by);
    }
    return by;
  }

  /**
   * A line under the row at `path` saying where its value is now (its code loading, or it could not be), its controls
   * working as ever; none with `undefined` or empty.
   */
  note(path: string, text: string | undefined): void {
    const current = this.#notes.value;
    if ((current[path] ?? '') === (text ?? '')) return;
    const next = { ...current };
    if (text) next[path] = text;
    else delete next[path];
    this.#notes.set(next);
  }

  /** The note of the row at `path` (`note`), told when it changes. */
  noteAt(path: string): ReadonlyState<string | undefined> {
    let at = this.#noteAt.get(path);
    if (!at) this.#noteAt.set(path, (at = derive(this.#notes, (n) => n[path])));
    return at;
  }

  /**
   * Marks the choices of the select (or choice) at `path` that cannot be picked now, each with why, by value; none or an
   * empty map: every one can. Its list shows them greyed with their reason, as they change while it is open, and the
   * keyboard skips them (a choice that cannot apply here at all is the host's `choiceWhen`, left out). The form's only:
   * `set` and `load` (an API, a session) still take such a value.
   */
  disableChoices(path: string, reasons: ReadonlyMap<unknown, string> | undefined): void {
    const all = this.#choicesDisabled.value;
    if (!reasons?.size && !all.has(path)) return;
    const next = new Map(all);
    if (reasons?.size) next.set(path, reasons);
    else next.delete(path);
    this.#choicesDisabled.set(next);
  }

  /** The unavailable choices of the select at `path` (`disableChoices`), told when they change. Cached per path. */
  choicesDisabled(path: string): ReadonlyState<ReadonlyMap<unknown, string> | undefined> {
    let at = this.#choicesDisabledAt.get(path);
    if (!at) {
      at = derive(this.#choicesDisabled, (all) => all.get(path));
      this.#choicesDisabledAt.set(path, at);
    }
    return at;
  }

  /**
   * The fields' errors by path (`name`; a group's `group/name`): a check on what is being typed, before anything runs
   * (visual-language B9). The form marks the field's control `aria-invalid` and writes the message on one line under it.
   */
  get errors(): ReadonlyState<Readonly<Record<string, string>>> {
    return this.#errors.asReadonly;
  }

  /** A field's error, told when it changes. Cached per path. */
  error(path: string): ReadonlyState<string | undefined> {
    let error = this.#fieldErrors.get(path);
    if (!error) {
      error = derive(this.#errors, (e) => e[path]);
      this.#fieldErrors.set(path, error);
    }
    return error;
  }

  /** Sets a field's error (a message), or clears it (`undefined` or empty). */
  setError(path: string, message: string | undefined): void {
    const current = this.#errors.value;
    if ((current[path] ?? '') === (message ?? '')) return;
    const next = { ...current };
    if (message) next[path] = message;
    else delete next[path];
    this.#errors.set(next);
  }

  /**
   * Whether a fold of the form is open (Advanced, a category, a choice's params), by its path in the form: kept for the
   * form's life, so a fold stays as the user left it when its rows render again (another choice and back, a reload).
   */
  fold(path: string, initial = false): State<boolean> {
    let fold = this.#folds.get(path);
    if (!fold) {
      fold = new State(initial);
      this.#folds.set(path, fold);
    }
    return fold;
  }
}

/** Params under one heading: a category's (PD `category`; its own fold), or those without one. */
export interface ParamSection {
  category?: string;
  names: string[];
}

/**
 * The params as the classic UI lays them out (v5 `ParameterControls`): the essential ones (`isEssential`) and the rest,
 * each in sections by category (those without one first, then the categories by name); hidden params and plain values
 * (`PD.Value`, data carried along) have no row. The rest fold under "Advanced" only when there are essential ones too.
 */
export function paramSections(params: PD.Params): { essentials: ParamSection[]; advanced: ParamSection[] } {
  const split = (essential: boolean) => {
    const plain: ParamSection = { names: [] };
    const byCategory = new Map<string, ParamSection>();
    for (const name of Object.keys(params)) {
      const param = params[name];
      if (param.isHidden || param.type === 'value' || !!param.isEssential !== essential) continue;
      if (!param.category) {
        plain.names.push(name);
        continue;
      }
      let section = byCategory.get(param.category);
      if (!section) {
        section = { category: param.category, names: [] };
        byCategory.set(param.category, section);
      }
      section.names.push(name);
    }
    const categories = [...byCategory.values()].sort((a, b) => (a.category! < b.category! ? -1 : 1));
    return plain.names.length ? [plain, ...categories] : categories;
  };
  return { essentials: split(true), advanced: split(false) };
}

/** Equal as data (a row's value: numbers, strings, vectors, records). */
function sameJson(a: unknown, b: unknown): boolean {
  return Object.is(a, b) || JSON.stringify(a) === JSON.stringify(b);
}
