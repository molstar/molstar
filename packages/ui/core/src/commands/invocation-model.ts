/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// An invocation's values (commands §3.1–3.4, §3.7): how it starts, its state and the views derived from it, setting any
// param, reshaping, moving between fields, the preview. `CommandInvocation` adds typing and running on top.

import { derive, type ReadonlyState, ReactiveModel, State } from '@molstar/core/reactive';
import { sameShallow, shallowEqualArrays } from '@molstar/core/util/object';
import { completeArgs, readFormats, startArgs } from './arguments.js';
import { type CommandParams, shownFields } from './fields.js';
import { type FieldValue, type FormFieldView, keptValues, readValue } from './flat-fields.js';
import type { InvocationInit, InvocationState } from './invocation-state.js';
import {
  type Built,
  build,
  type FieldChoices,
  type FieldRange,
  fieldRange,
  type InvocationOptions,
  isNumeric,
  listChoices,
  missingFields,
  nextEmpty,
  optionsOf,
  type SentenceField,
  sentenceFields,
  split,
} from './sentence.js';
import { readTail } from './tail.js';
import { refusalOf } from './validate.js';
import { formatLabel, withControl } from './format.js';
import type { CommandArgs, CommandDefinition, CommandFormat, CommandValues, FormatControl } from './types.js';

/** The active field's second control (commands §2.2): its format's, for the text as it is, and the value picked. */
export interface FieldControl extends FormatControl {
  field: string;
  value: string;
}

export const errorMessage = (e: unknown) => (e instanceof Error ? e.message : String(e));

export abstract class InvocationModel<Ctx> extends ReactiveModel {
  readonly command: CommandDefinition<Ctx>;
  protected readonly init: InvocationInit<Ctx>;
  #built: Built;
  #values: Record<string, FieldValue> = {};
  #options: Record<string, unknown> = {};
  /** The sentence's fields that show for the values (`Field.hideIf`), the same list while they are the same. */
  #shown: readonly FormFieldView[] = [];
  readonly #state: State<InvocationState>;
  /** Words of the tail no field took: the subclass types them into the first empty field. */
  protected readonly tailRest: readonly string[];
  /** What the preview shows now: the values, the options and the highlighted choice it was drawn for. */
  #previewKey: readonly unknown[] | undefined;
  #previewDeps: readonly unknown[] = [];

  /** The sentence's fields as they read (commands §3.2). */
  readonly sentence: ReadonlyState<readonly SentenceField[]>;
  /** What the active field takes (commands §3.3); none without an active field. */
  readonly choices: ReadonlyState<FieldChoices | undefined>;
  /**
   * The active field's slider range (commands §3.3), the same object while the field and its bounds are: a view keyed
   * on it (a slider under the pointer) is not built again when the value changes.
   */
  readonly range: ReadonlyState<FieldRange | undefined>;
  /** The params the sentence does not hold, their values and what differs (commands §3.4). */
  readonly options: ReadonlyState<InvocationOptions>;
  /** The active field's second control while its format offers one for the text (commands §2.2). */
  readonly control: ReadonlyState<FieldControl | undefined>;

  constructor(init: InvocationInit<Ctx>) {
    super();
    const { command, context } = init;
    this.command = command;
    this.init = init;
    // What every way in starts with (commands §2.5), what does not fit left for the person to say; then the tail: typed
    // words win.
    const start = startArgs(command, {
      ctx: context.value,
      ...(init.offered ? { offered: init.offered } : {}),
      ...(init.given ? { given: init.given } : {}),
      ...(init.readParam ? { read: init.readParam } : {}),
    });
    readFormats(command, init.formats, start.values, context.value);
    let built = split(command, start.params, start.takes);
    const initial = keptValues(built.fields, start.values as CommandValues);
    // the rest are options set: no sentence holds them (commands §3.4)
    const optionsOver = (b: Built) =>
      Object.fromEntries(
        Object.entries(start.values).filter(([k]) => k in b.takes && !b.fields.some((f) => f.id === k)),
      );
    this.#options = optionsOver(built);
    const tail = readTail({
      fields: built.fields,
      tail: init.tail ?? '',
      initial,
      defaulted: new Set(Object.keys(initial)),
      formats: init.formats,
      ctx: context.value,
    });
    Object.assign(initial, tail.values);
    // The tail set a field that reshapes the params ("from an archive"): the params the values make.
    if (command.reshapes?.some((k) => tail.values[k] !== undefined)) {
      built = build(command, context.value, { ...this.#options, ...initial }, init.readParam);
      this.#options = optionsOver(built);
      const kept = keptValues(built.fields, initial);
      for (const k of Object.keys(initial)) if (!(k in kept)) delete initial[k];
    }
    this.#built = built;
    this.#values = initial;
    this.tailRest = tail.rest;
    const fields = this.#showing();
    const blocked = this.blockedReason();
    // The first empty field, or the last one when all are filled (Enter runs; a slider shows).
    const field = nextEmpty(fields, initial) ?? fields[fields.length - 1]?.id;
    // Compared shallowly: a patch that changes nothing tells nothing.
    this.#state = new State<InvocationState>(
      {
        status: 'editing',
        takes: built.takes,
        params: built.params,
        fields,
        formOnly: built.formOnly,
        action: command.action ?? 'Run',
        values: initial,
        optionValues: this.#options,
        controls: {},
        ...(field ? { field } : {}),
        text: '',
        pick: -1,
        proposed: [],
        missing: missingFields(fields, initial),
        canAssist: false,
        ...(blocked ? { blocked } : {}),
      },
      sameShallow,
    );

    // Narrow slices of the state: a view recomputes only when what it reads changed (reactive §4: a chain stops at the
    // first unchanged value).
    const slice = <K extends keyof InvocationState>(k: K) => derive(this.#state, (s) => s[k]);
    const sFields = slice('fields');
    const sValues = slice('values');
    const sField = slice('field');
    const sTakes = slice('takes');
    // a format's value reads as its label (a ref as its item's name): read again as the context changes
    this.sentence = derive(
      [sTakes, sFields, sValues, sField, slice('proposed'), slice('error'), context],
      (takes, fields, values, field, proposed, error, ctx) =>
        sentenceFields(takes, fields, values, field, proposed, error, (f, v) => formatLabel(this.formatOf(f), v, ctx)),
    );
    // The active field's own value: a set of another field (or an option) does not list the choices again.
    const sValue = derive([sValues, sField], (values, field) => (field === undefined ? undefined : values[field]));
    const sControls = slice('controls');
    this.choices = derive(
      [sFields, sValue, sField, slice('text'), context, sControls],
      (fields, value, field, text, ctx) => {
        const f = fields.find((x) => x.id === field);
        return f ? listChoices(f, text, value, command.fields?.[f.id], this.formatOf(f), ctx) : undefined;
      },
    );
    this.control = derive(
      [sFields, sValue, sField, slice('text'), context, sControls],
      (fields, value, field, text, ctx, controls) => {
        const f = fields.find((x) => x.id === field);
        const format = f?.format ? init.formats.get(f.format) : undefined;
        if (!f || !format?.control) return undefined;
        let c: FormatControl | undefined;
        try {
          c = format.control(text || (typeof value === 'string' ? value : ''), ctx);
        } catch {
          c = undefined;
        }
        return c ? { ...c, field: f.id, value: controls[f.id] ?? c.default } : undefined;
      },
      sameShallow,
    );
    this.range = derive(
      [sFields, sField],
      (fields, field) => fieldRange(fields.find((x) => x.id === field)),
      sameShallow,
    );
    this.options = derive([sTakes, slice('formOnly'), slice('optionValues'), sValues], optionsOf);

    // `blocked` follows `when` both ways; the preview follows the context and the values.
    this.listenPermanently(context, () => {
      const blocked = this.blockedReason();
      if (blocked !== this.#state.value.blocked) this.patch({ blocked });
      this.updatePreview();
    });
    let judged = [this.#values, this.#options];
    this.listenPermanently(this.#state, () => {
      // whether it can run may be about the values it has now
      if (judged[0] !== this.#values || judged[1] !== this.#options) {
        judged = [this.#values, this.#options];
        const blocked = this.blockedReason();
        if (blocked !== this.#state.value.blocked) this.patch({ blocked });
      }
      this.updatePreview();
    });
  }

  get state(): ReadonlyState<InvocationState> {
    return this.#state.asReadonly;
  }

  /** What the command takes now, as its `params` gave it. */
  get params(): CommandParams {
    return this.#built.params;
  }

  /** The sentence's values now. */
  values(): Record<string, FieldValue | undefined> {
    return { ...this.#values };
  }

  /** What a run would get now: the sentence's values, the options set, the params' defaults for the rest. */
  args(): CommandArgs {
    return completeArgs(this.#built.takes, { ...this.#values, ...this.#options });
  }

  // --- Moving between fields (commands §3.2) ------------------------------------------------------

  /** Makes a field of the sentence the one being typed into. */
  focus(field: string): void {
    if (!this.fieldOf(field) || !this.editing()) return;
    this.patch({ field, text: '', pick: -1, canAssist: false, error: undefined });
  }

  /** Moves to the next (or previous) field, wrapping. */
  step(delta: 1 | -1): void {
    if (!this.editing()) return;
    const { fields, field } = this.#state.value;
    const i = fields.findIndex((f) => f.id === field);
    const next = fields[(i + delta + fields.length) % fields.length];
    if (next) this.focus(next.id);
  }

  /** Backspace in an empty field: clears its value, else goes back a field. False at the very start. */
  back(): boolean {
    const s = this.#state.value;
    if (!this.editing() || s.text) return true;
    if (s.field && s.values[s.field] !== undefined) {
      this.clear(s.field);
      return true;
    }
    const i = s.fields.findIndex((f) => f.id === s.field);
    if (i > 0) {
      this.focus((s.fields[i - 1] as FormFieldView).id);
      return true;
    }
    return false;
  }

  // --- Setting values (commands §3.4) ----------------------------------------------------------------

  /**
   * Sets any param: a field of the sentence (checked; the active field moves on to the next empty one unless `stay`),
   * or an option (a form-only or hidden param: what a run, the preview and `check` get over its default). `undefined`
   * clears it. False when not editing, for an unknown name, or for a value the field does not take.
   */
  set(name: string, value: unknown, options: { proposed?: boolean; stay?: boolean } = {}): boolean {
    if (!this.editing()) return false;
    if (value === undefined) return this.clear(name);
    const f = this.fieldOf(name);
    if (!f) {
      if (!(name in this.#built.takes)) return false;
      this.#options = { ...this.#options, [name]: value };
      this.patch({ optionValues: this.#options, error: undefined });
      this.#reshape(name);
      return true;
    }
    const read = readValue(f, value as FieldValue);
    if (read === undefined) return this.fail(name, `Not a valid ${f.label}.`);
    if (this.#values[name] !== read) this.#values = { ...this.#values, [name]: read };
    const s = this.#state.value;
    const values = this.#values;
    const fields = this.#showing();
    const active = s.field === name;
    // The same array unless it changes: a set that changes nothing leaves the state as it was.
    const listed = s.proposed.includes(name);
    const proposed =
      !!options.proposed === listed
        ? s.proposed
        : listed
          ? s.proposed.filter((x) => x !== name)
          : [...s.proposed, name];
    this.patch({
      values,
      field: options.stay || !active ? s.field : (nextEmpty(fields, values, name) ?? name),
      ...(active ? { text: '', pick: -1 } : {}),
      canAssist: false,
      error: undefined,
      proposed,
    });
    this.#reshape(name);
    return true;
  }

  /** Empties a field of the sentence, or puts an option back to its default. */
  clear(name: string): boolean {
    if (!this.editing()) return false;
    if (!this.fieldOf(name)) {
      if (!(name in this.#options)) return name in this.#built.takes;
      const { [name]: _, ...rest } = this.#options;
      this.#options = rest;
      this.patch({ optionValues: rest });
      this.#reshape(name, true);
      return true;
    }
    if (this.#values[name] !== undefined) {
      const { [name]: _, ...rest } = this.#values;
      this.#values = rest;
    }
    const s = this.#state.value;
    this.patch({
      values: this.#values,
      proposed: s.proposed.filter((x) => x !== name),
      ...(s.field === name ? { pick: -1 } : {}),
    });
    this.#reshape(name, true);
    return true;
  }

  /**
   * Sets the active field's second control (commands §2.2): the format reads the field's text by it from now on, the
   * choices listed again. False when not editing or the field has none now.
   */
  setControl(value: string): boolean {
    const c = this.control.value;
    if (!this.editing() || !c || !c.options.some(([v]) => v === value)) return false;
    const s = this.#state.value;
    this.patch({ controls: { ...s.controls, [c.field]: value }, error: undefined, pick: -1 });
    return true;
  }

  // --- For the subclass ------------------------------------------------------------------------------

  /** The sentence's fields that show now. */
  protected get fields(): readonly FormFieldView[] {
    return this.#showing();
  }

  #showing(): readonly FormFieldView[] {
    const { fields, takes } = this.#built;
    const ids = shownFields(
      takes,
      fields.map((f) => f.id),
      this.args(),
    );
    const now = ids.length === fields.length ? fields : fields.filter((f) => ids.includes(f.id));
    if (!shallowEqualArrays(now, this.#shown)) this.#shown = now;
    return this.#shown;
  }

  protected fieldOf(id: string | undefined): FormFieldView | undefined {
    return id === undefined ? undefined : this.#built.fields.find((f) => f.id === id);
  }

  /** The field's format, with its second control's value as picked (commands §2.2). */
  protected formatOf(f: FormFieldView): CommandFormat<Ctx> | undefined {
    const format = f.format ? this.init.formats.get(f.format) : undefined;
    return format && withControl(format, this.#state?.value.controls[f.id]);
  }

  protected blockedReason(): string | undefined {
    try {
      return refusalOf(this.command.when?.(this.init.context.value, this.args()))?.message;
    } catch (e) {
      return errorMessage(e);
    }
  }

  protected editing(): boolean {
    return this.#state.value.status === 'editing';
  }

  protected fail(field: string, text: string, hint?: string): false {
    this.patch({ error: { field, message: text, ...(hint ? { hint } : {}) } });
    return false;
  }

  /** Sets fields of the state; an `undefined` removes one. Nothing changes once closed, except to close. */
  protected patch(partial: Partial<InvocationState>): void {
    const s = this.#state.value;
    if (s.status === 'closed' && partial.status !== 'closed') return;
    const next = { ...s, ...partial } as InvocationState;
    for (const k in partial) {
      const key = k as keyof InvocationState;
      if (partial[key] === undefined) delete next[key];
    }
    if ('values' in partial || 'fields' in partial || 'optionValues' in partial) {
      next.fields = this.#showing();
      // the active field says nothing any more: on to the next one
      if (next.field !== undefined && !next.fields.some((f) => f.id === next.field)) {
        const to = nextEmpty(next.fields, next.values) ?? next.fields[next.fields.length - 1]?.id;
        if (to === undefined) delete next.field;
        else next.field = to;
        next.text = '';
        next.pick = -1;
      }
      // The same list unless it changed: a patch that changes nothing tells nothing (the state is compared shallowly).
      const missing = missingFields(next.fields, next.values);
      next.missing = shallowEqualArrays(missing, s.missing) ? s.missing : missing;
    }
    this.#state.set(next);
  }

  /** Clears the preview this drew; `always`, whatever is drawn (a run that is done: its effect replaces any preview). */
  protected clearPreview(always = false): void {
    if (always || this.#previewKey !== undefined) this.init.preview?.clear();
    this.#previewKey = undefined;
  }

  /**
   * The preview is what Enter would run (commands §3.7): the values with the highlighted choice, the options, the same
   * context; drawn once the required fields are filled and `when` allows, cleared otherwise. Only while editing: a run
   * keeps it as it was (the run's own edit must not redraw it).
   */
  protected updatePreview(): void {
    const sink = this.init.preview;
    const s = this.#state.value;
    if (!sink || !this.command.preview || s.status !== 'editing') return;
    let values: CommandValues = this.#values;
    const picked = s.pick >= 0 ? this.choices.value?.items[s.pick] : undefined;
    const f = this.fieldOf(s.field);
    if (picked && f && !picked.fill) {
      const v = readValue(f, isNumeric(f) ? Number(picked.value) : picked.value);
      if (v !== undefined) values = { ...values, [f.id]: v };
    }
    const ready = !s.blocked && this.#showing().every((x) => !x.required || values[x.id] !== undefined);
    const key = ready ? [this.#values, this.#options, picked?.value] : undefined;
    const ctx = this.init.context.value;
    const deps = this.init.previewDeps?.(ctx) ?? [ctx];
    if (sameKey(key, this.#previewKey) && shallowEqualArrays(deps, this.#previewDeps)) return;
    const shown = this.#previewKey !== undefined;
    this.#previewKey = key;
    this.#previewDeps = deps;
    if (!key) {
      if (shown) sink.clear();
      return;
    }
    try {
      sink.set(this.command.preview(completeArgs(this.#built.takes, { ...values, ...this.#options }), ctx));
    } catch {
      // A preview that fails shows nothing.
      this.#previewKey = undefined;
      if (shown) sink.clear();
    }
  }

  /** A param that reshapes the params changed: the params the values make now, keeping what fits. */
  #reshape(changed: string, cleared = false): void {
    if (!this.command.reshapes?.includes(changed)) return;
    let built: Built;
    try {
      built = build(this.command, this.init.context.value, { ...this.#values, ...this.#options }, this.init.readParam);
    } catch (e) {
      // The params as they were stay: only a field's error says what went wrong.
      this.fail(changed, errorMessage(e));
      return;
    }
    if (built.key === this.#built.key) return;
    this.#built = built;
    this.#values = keptValues(built.fields, this.#values);
    this.#options = Object.fromEntries(Object.entries(this.#options).filter(([k]) => k in built.takes));
    // Cleared, it stays on the field (as Backspace does elsewhere); set, it moves on to what is empty.
    const field = cleared ? changed : (nextEmpty(this.#showing(), this.#values, changed) ?? changed);
    this.patch({
      takes: built.takes,
      params: built.params,
      fields: built.fields,
      formOnly: built.formOnly,
      values: this.#values,
      optionValues: this.#options,
      field: built.fields.some((f) => f.id === field) ? field : built.fields[0]?.id,
      text: '',
      pick: -1,
    });
  }
}

/** Two preview keys (none: nothing drawn) are the same: both none, or the same items. */
function sameKey(a: readonly unknown[] | undefined, b: readonly unknown[] | undefined): boolean {
  return a === b || (!!a && !!b && shallowEqualArrays(a, b));
}
