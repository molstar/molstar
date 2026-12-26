/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `plugin.models.settings` (`_spec/security.md`, Persistence › Privacy): the composition's settings by area (a
// feature's `settings` params, the device, the keys, the layout), each patch checked deeply (EC-246: unknown names
// fail with the allowed keys, values out of range with the range), "already so" changes nothing, never undone. What
// the person set that differs from the params' defaults is kept as a preference (`settings`, `layout` stores; the keys
// are a behavior's); a host's values for the run (`config.settings.overrides`) show over the kept ones, never kept,
// under what the person sets in the run; a store another tab wrote is re-read; forgetting a store resets its areas.

import { State } from '@molstar/core/reactive';
import type { ReadonlyState } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { type ArgsProblem, checkArgs, mergeArgs } from '@molstar/ui/commands/validate';
import { paramFields } from '@molstar/ui/forms/param-fields';
import type { PreferenceStore, StructStores } from '../../persistence/stores.js';
import { type CodedError, codedError } from '../../reporting/errors.js';
import type { StructIssue } from '../../reporting/log.js';

type Values = Readonly<Record<string, unknown>>;

/** One area of the Settings page: a feature's params, or a free-form one with its own check (keys, layout). */
export interface SettingsArea {
  readonly id: string;
  readonly title?: string;
  /** Checked deeply by the params (`checkArgs`); a free-form area has none. */
  readonly params?: PD.Params;
  /** A free-form area's check of a patch. */
  check?(values: Values): ArgsProblem | undefined;
  /** Where it is kept: `settings` by default. */
  readonly store?: PreferenceStore;
}

const plain = (v: unknown): v is Record<string, unknown> => !!v && typeof v === 'object' && !Array.isArray(v);

/** `layout`: the shell's (docks, sizes, pins, open tabs), free-form, kept in `layout`. */
export const LayoutArea: SettingsArea = {
  id: 'layout',
  title: 'Layout',
  store: 'layout',
  check(values) {
    for (const [k, v] of Object.entries(values))
      if (typeof v === 'function' || typeof v === 'symbol' || typeof v === 'bigint')
        return { field: `layout.${k}`, message: `"layout.${k}" takes data.`, allowed: ['data'] };
    return undefined;
  },
};

/** Deep equality of JSON-like values: what "already so" means. */
function same(a: unknown, b: unknown): boolean {
  if (Object.is(a, b)) return true;
  if (typeof a !== 'object' || typeof b !== 'object' || a === null || b === null) return false;
  if (Array.isArray(a) !== Array.isArray(b)) return false;
  const ka = Object.keys(a);
  const kb = Object.keys(b);
  if (ka.length !== kb.length) return false;
  for (const k of ka) if (!same((a as Values)[k], (b as Values)[k])) return false;
  return true;
}

/** What of `values` differs from `defaults`, deeply: what is kept. */
function diff(values: Values, defaults: Values): Values {
  const out: Record<string, unknown> = {};
  for (const [k, v] of Object.entries(values)) {
    const d = defaults[k];
    if (same(v, d)) continue;
    out[k] = plain(v) && plain(d) ? diff(v, d) : v;
  }
  return out;
}

interface Area {
  readonly def: SettingsArea;
  /** The params' own defaults: what the person's values are kept as a difference from. */
  readonly defaults: Values;
  /** The host's values for this run (`config.settings.overrides`): over the kept ones, never kept. */
  host: Values | undefined;
  /** The person's values: the defaults with what is kept and what was set this run over them. */
  readonly person: State<Values>;
  /** What the person set this run: over the host's values. */
  set: Values;
  readonly state: State<Values>;
}

export class SettingsModel {
  private readonly areas = new Map<string, Area>();
  readonly #uiTheme = new State<'light' | 'dark'>('light');
  /** The UI theme shown now: the viewer's, resolved by it (a host may set it); `light` headless. Never kept. */
  readonly uiTheme: ReadonlyState<'light' | 'dark'> = this.#uiTheme.asReadonly;
  private readonly empty = new State<Values>({});
  private readonly unlisten: () => void;
  /** By store, what it holds of areas not kept here (another composition's): written back as it was read. */
  private readonly others = new Map<PreferenceStore, Record<string, Values>>();

  constructor(
    areas: readonly SettingsArea[],
    private readonly stores: StructStores,
    private readonly report: (issue: StructIssue) => void = () => {},
    hostValues: Readonly<Record<string, Values>> = {},
  ) {
    for (const def of areas) {
      if (this.areas.has(def.id)) throw new Error(`Two settings areas are named "${def.id}"`);
      const defaults = def.params ? (PD.getDefaultValues(def.params) as Values) : {};
      this.areas.set(def.id, {
        def,
        defaults,
        host: undefined,
        person: new State(defaults),
        set: {},
        state: new State(defaults),
      });
      // the host's values for this run (`config.settings.overrides`): checked as a patch, never kept
      const host = hostValues[def.id];
      if (host === undefined) continue;
      const problem = this.check(def.id, host);
      if (problem) throw problem;
      const a: Area = { def, defaults, host, person: new State(defaults), set: {}, state: new State(defaults) };
      a.state.set(this.shown(a));
      this.areas.set(def.id, a);
    }
    this.unlisten = stores.onExternalChange((store) => {
      if (store === 'settings' || store === 'keymap' || store === 'layout') void this.reload(store);
    });
  }

  /** The viewer writes the theme it shows (a change outside any run: its behaviors run as the host). */
  setUiTheme(theme: 'light' | 'dark'): void {
    this.#uiTheme.set(theme);
  }

  /** Whether a store that keeps between visits is composed (`options.storage`): Settings' Storage says so. */
  get keeps(): boolean {
    return this.stores.keeps;
  }

  /** Whether anything written outlives the visit (`config.persist.keep`). */
  get keepsAny(): boolean {
    return this.stores.keepsAny;
  }

  /** Whether what the person sets in every area outlives the visit. */
  get keepsAll(): boolean {
    return (
      this.keeps && [...this.areas.values()].every((a) => this.stores.isAreaKept(a.def.store ?? 'settings', a.def.id))
    );
  }

  /** The area ids, in the order composed. */
  get ids(): readonly string[] {
    return [...this.areas.keys()];
  }

  /** The device's area (`device`); an empty one until a feature composes it. */
  get device(): ReadonlyState<Values> {
    return this.group('device');
  }

  group(area: string): ReadonlyState<Values> {
    return (this.areas.get(area)?.state ?? this.empty).asReadonly;
  }

  /** The person's own values of an area, what is kept: without the host's over them. */
  person(area: string): ReadonlyState<Values> {
    return (this.areas.get(area)?.person ?? this.empty).asReadonly;
  }

  /** One area's values, or every area's by id. */
  get(area?: string): Values {
    if (area === undefined) return Object.fromEntries([...this.areas].map(([id, a]) => [id, a.state.value]));
    const a = this.areas.get(area);
    if (!a) throw this.unknownArea(area);
    return a.state.value;
  }

  /** The first problem with a patch, or undefined: the area, then every name and value, deeply (EC-246). */
  check(area: string, values: unknown): CodedError | undefined {
    const a = this.areas.get(area);
    if (!a) return this.unknownArea(area);
    if (!plain(values))
      return codedError('struct.settings.invalid', '"values" takes an object.', undefined, undefined, {
        field: 'values',
      });
    const problem = a.def.params ? checkArgs(paramFields(a.def.params), values, `${area}.`) : a.def.check?.(values);
    return problem
      ? codedError('struct.settings.invalid', problem.message, undefined, undefined, {
          field: problem.field,
          allowed: problem.allowed,
        })
      : undefined;
  }

  /** Applies a checked patch; `changed: false` when every value was already so. Kept, debounced; never undone. */
  set(area: string, values: Values): { changed: boolean } {
    const problem = this.check(area, values);
    if (problem) throw problem;
    const a = this.areas.get(area)!;
    const person = this.merge(a, a.person.value, values);
    const next = this.merge(a, a.state.value, values);
    const changed = !same(next, a.state.value);
    // one the host shows already, picked: nothing changes on the page, and it is the person's from now on
    if (!changed && same(person, a.person.value)) return { changed };
    a.set = this.merge(a, a.set, values);
    a.person.set(person);
    if (changed) a.state.set(next);
    this.keep(a.def.store ?? 'settings');
    return { changed };
  }

  /**
   * A host's values from now on, as `config.settings.overrides` gives them at creation: over what the person set until
   * now, never kept; what the person sets later is over them again; one `undefined` is the host's no more. Throws on
   * what the area does not take.
   */
  setHost(area: string, values: Values): void {
    const problem = this.check(area, values);
    if (problem) throw problem;
    const a = this.areas.get(area)!;
    const without = (of: Values) =>
      Object.fromEntries(Object.entries(of).filter(([k]) => values[k] !== undefined || !(k in values)));
    a.host = without(this.merge(a, a.host ?? {}, without(values)));
    a.set = Object.fromEntries(Object.entries(a.set).filter(([k]) => !(k in values)));
    a.state.set(this.shown(a));
  }

  /** Reads what is kept and applies it (at creation); a kept value that no longer fits is dropped with one line. */
  async load(): Promise<void> {
    for (const store of ['settings', 'keymap', 'layout'] as const) await this.reload(store);
  }

  /**
   * The areas kept in `store` back to their defaults (the host's over them): forgetting a store resets what is shown.
   * One not kept is the visit's, and stays.
   */
  reset(store: PreferenceStore): void {
    this.others.delete(store);
    for (const a of this.areas.values())
      if ((a.def.store ?? 'settings') === store && this.stores.isAreaKept(store, a.def.id)) {
        a.person.set(a.defaults);
        a.set = {};
        a.state.set(this.shown(a));
      }
  }

  dispose(): void {
    this.unlisten();
  }

  private merge(a: Area, base: Values, patch: Values): Values {
    return a.def.params ? mergeArgs(paramFields(a.def.params), { ...base }, patch) : { ...base, ...patch };
  }

  /** What shows: the person's values, the host's over them, what the person set this run over both. */
  private shown(a: Area): Values {
    if (!a.host) return a.person.value;
    return this.merge(a, this.merge(a, a.person.value, a.host), a.set);
  }

  private async reload(store: PreferenceStore) {
    const kept = await this.stores.read<Record<string, Values>>(store);
    this.others.set(
      store,
      Object.fromEntries(
        Object.entries(kept ?? {}).filter(([id]) => this.areas.has(id) && !this.stores.isAreaKept(store, id)),
      ),
    );
    for (const a of this.areas.values()) {
      // (an area not kept is the visit's: another tab's write is not its)
      if ((a.def.store ?? 'settings') !== store || !this.stores.isAreaKept(store, a.def.id)) continue;
      const v = kept?.[a.def.id];
      const problem = v === undefined ? undefined : this.check(a.def.id, v);
      if (problem)
        this.report({
          code: 'struct.settings.dropped',
          severity: 'info',
          message: `The kept ${a.def.id} settings no longer fit (${problem.message}); the defaults are used`,
        });
      a.person.set(v === undefined || problem ? a.defaults : this.merge(a, a.defaults, v));
      a.state.set(this.shown(a));
    }
  }

  private keep(store: PreferenceStore) {
    const kept: Record<string, Values> = { ...this.others.get(store) };
    for (const [id, a] of this.areas) {
      if ((a.def.store ?? 'settings') !== store || !this.stores.isAreaKept(store, id)) continue;
      // the person's values only: the host's never reach the store
      const d = diff(a.person.value, a.defaults);
      if (Object.keys(d).length) kept[id] = d;
    }
    this.stores.writePreference(store, kept);
  }

  private unknownArea(area: string) {
    const allowed = this.ids;
    return codedError(
      'struct.settings.invalid',
      `Unknown settings area "${area}". Allowed: ${allowed.join(', ')}.`,
      undefined,
      undefined,
      { field: 'area', allowed },
    );
  }
}
