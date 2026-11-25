/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Settings mock's stand-in plugin parts: the preferences (`models.settings`, `settings.set`, no undo step), the look
// (`canvas.set`, a commit: one undo step per edit, coalesced by `viewerSpec.settings.debounceMs`), the fake store behind
// the Storage view (`storage.forget`, `storage.clear`) and the stage's status line. Fake data; deleted with the mock.

import { State } from '@molstar/core/reactive';
import { StatusModel } from '@molstar/ui/status/status-model';
import { type CommandResult, FakeStructPlugin } from '../../support/fake-plugin.js';
import {
  type Area,
  changedKeys,
  defaultLook,
  defaultPrefs,
  type Look,
  labelOf,
  lookSections,
  type Prefs,
  prefAreas,
} from './settings-params.js';

/** `viewerSpec.settings.debounceMs`: an edit is one step, not one per keystroke. */
export const DebounceMs = 150;
/** `config.persist.debounceMs`: the store is written once a slider drag rests. */
export const PersistMs = 500;

/** A store of persistence.md, as the Storage view lists it. */
export interface StoreItem {
  readonly id: 'settings' | 'keymap' | 'layout' | 'recents' | 'presets' | 'sessions';
  readonly label: string;
  /** "12 items" for a store of items; absent for one value. */
  readonly count?: number;
  readonly bytes: number;
  /** When it was written (ms since the epoch). */
  readonly at: number;
}

export const bytesText = (b: number) =>
  b < 1024 ? `${b} B` : b < 1024 ** 2 ? `${(b / 1024).toFixed(1)} KB` : `${(b / 1024 ** 2).toFixed(1)} MB`;

const minute = 60_000;
export function ageText(at: number, now = Date.now()): string {
  const d = Math.max(0, now - at);
  if (d < minute) return 'just now';
  if (d < 60 * minute) return `${Math.round(d / minute)} min ago`;
  if (d < 24 * 60 * minute) return `${Math.round(d / (60 * minute))} h ago`;
  const days = Math.round(d / (24 * 60 * minute));
  return days === 1 ? 'yesterday' : `${days} days ago`;
}

/** A step of the history (the look only: preferences are no step). */
interface Step {
  readonly label: string;
  readonly look: Look;
}

export type StorageOption = 'full' | 'empty' | 'none';

export interface SettingsMockOptions {
  /** Values that differ from the defaults, by area, at the start. */
  readonly prefs?: Prefs;
  readonly look?: Look;
  /** `full`: a store is passed with what a person keeps; `empty`: a store, nothing kept; `none`: no store (EC-243). */
  readonly storage?: StorageOption;
  readonly panel?: 'settings' | 'canvas';
}

const merge = (base: Record<string, any>, patch: Record<string, any>) => ({ ...base, ...patch });
const same = (a: unknown, b: unknown) => JSON.stringify(a) === JSON.stringify(b);

export class SettingsMock {
  readonly plugin = new FakeStructPlugin({ scene: [] });
  /** The stage's status line: a finished action is a toast (`@molstar/ui`'s `StatusModel`; fades, logged, spoken). */
  readonly status = new StatusModel();
  /** The preferences by area (`models.settings`). */
  readonly prefs: State<Prefs>;
  /** The view's look by section (`scene.canvas.main`), the live one: an edit shows at once, its command after a rest. */
  readonly look: State<Look>;
  /** Which view the panel shows (the mock's stand-in for the rail's Settings and the toolbar's canvas settings). */
  readonly panel: State<'settings' | 'canvas'>;
  /** Whether the composition passed a store (`options.storage`); false: "keeps nothing between visits". */
  readonly hasStore: State<boolean>;
  readonly storage: State<readonly StoreItem[]>;
  readonly past = new State<readonly Step[]>([]);
  readonly future = new State<readonly Step[]>([]);
  /** The Forget awaiting its second press (the place it was asked, once): a store id, or `all`. */
  readonly confirming = new State<string | undefined>(undefined);
  /** The device settings as the readout under the stage shows them. */
  readonly commandsRun = new State(0);

  readonly #timers = new Map<string, ReturnType<typeof setTimeout>>();
  readonly #pending = new Map<string, Record<string, any>>();
  #confirmTimer: ReturnType<typeof setTimeout> | undefined;
  #persistTimer: ReturnType<typeof setTimeout> | undefined;

  constructor(options: SettingsMockOptions = {}) {
    const prefs = defaultPrefs();
    for (const [area, values] of Object.entries(options.prefs ?? {})) prefs[area] = merge(prefs[area], values);
    this.prefs = new State(prefs);
    const look = defaultLook();
    for (const [section, values] of Object.entries(options.look ?? {})) look[section] = merge(look[section], values);
    this.look = new State(look);
    this.panel = new State(options.panel ?? 'settings');
    const storage = options.storage ?? 'full';
    this.hasStore = new State(storage !== 'none');
    this.storage = new State<readonly StoreItem[]>(storage === 'full' ? seededStore() : []);
    if (storage !== 'none') this.#writeSettingsStore();
    this.#register();
  }

  dispose() {
    for (const t of this.#timers.values()) clearTimeout(t);
    clearTimeout(this.#confirmTimer);
    clearTimeout(this.#persistTimer);
    this.status.retire();
  }

  // --- Edits from the forms: the live value is the form's; the command runs once the edit rests ---

  /** Whether an area has an edit that has not been committed yet (a form never takes a change mid-edit, EC-42). */
  editing(scope: 'prefs' | 'look', area: string): boolean {
    return this.#pending.has(`${scope}:${area}`);
  }

  /** A form changed one value: preferences go to `settings.set`, the look to `canvas.set`; the backend to its own command. */
  edit(scope: 'prefs' | 'look', area: string, key: string, value: unknown) {
    if (scope === 'prefs' && area === 'renderer' && key === 'backend') {
      this.plugin.commands.run('canvas.set-backend', { backend: value });
      return;
    }
    const id = `${scope}:${area}`;
    this.#pending.set(id, { ...this.#pending.get(id), [key]: value });
    // The look is drawn as it is dragged (a preview, transient); the one command and its step come at rest.
    if (scope === 'look') {
      this.#beforeEdit ??= this.look.value;
      this.look.set({ ...this.look.value, [area]: merge(this.look.value[area], { [key]: value }) });
    }
    clearTimeout(this.#timers.get(id));
    this.#timers.set(
      id,
      setTimeout(() => this.#flush(id), DebounceMs),
    );
  }

  #flush(id: string) {
    const patch = this.#pending.get(id);
    this.#pending.delete(id);
    this.#timers.delete(id);
    if (!patch) return;
    const [scope, area] = id.split(':');
    if (scope === 'prefs') this.plugin.commands.run('settings.set', { [area]: patch });
    // The commit's step restores the look before this edit began.
    else this.plugin.commands.run('canvas.set', { view: 'main', look: { [area]: patch } });
    this.commandsRun.set(this.commandsRun.value + 1);
  }
  #beforeEdit: Look | undefined;

  /** Back to an area's (or a section's) defaults: one command with every default. */
  setDefaults(scope: 'prefs' | 'look', area: Area) {
    const defaults = scope === 'prefs' ? defaultPrefs()[area.id] : defaultLook()[area.id];
    const current = scope === 'prefs' ? this.prefs.value[area.id] : this.look.value[area.id];
    const patch = Object.fromEntries(changedKeys(area.params, current).map((k) => [k, defaults[k]]));
    if (!Object.keys(patch).length) return;
    // A pending edit is superseded.
    const id = `${scope}:${area.id}`;
    clearTimeout(this.#timers.get(id));
    this.#timers.delete(id);
    this.#pending.delete(id);
    if (scope === 'prefs') this.plugin.commands.run('settings.set', { [area.id]: patch });
    else this.plugin.commands.run('canvas.set', { view: 'main', look: { [area.id]: patch } });
    this.status.post(`${area.title} set to the defaults`, 'success');
  }

  /** The Storage view's Forget: asks once, in place, then runs (forgetting kept data cannot be undone). */
  forget(store: StoreItem['id'] | 'all') {
    if (this.confirming.value !== store) {
      this.confirming.set(store);
      clearTimeout(this.#confirmTimer);
      this.#confirmTimer = setTimeout(() => this.confirming.set(undefined), 4000);
      return;
    }
    clearTimeout(this.#confirmTimer);
    this.confirming.set(undefined);
    if (store === 'all') this.plugin.commands.run('storage.clear', {});
    else this.plugin.commands.run('storage.forget', { store });
  }

  // --- Writing the fake store ---

  #writeSettingsStore() {
    if (!this.hasStore.value) return;
    const changed: Prefs = {};
    for (const area of prefAreas) {
      const keys = changedKeys(area.params, this.prefs.value[area.id]);
      if (keys.length) changed[area.id] = Object.fromEntries(keys.map((k) => [k, this.prefs.value[area.id][k]]));
    }
    const rest = this.storage.value.filter((s) => s.id !== 'settings');
    const bytes = JSON.stringify(changed).length;
    this.storage.set(
      Object.keys(changed).length ? [{ id: 'settings', label: 'Settings', bytes, at: Date.now() }, ...rest] : rest,
    );
  }

  #persistLater() {
    clearTimeout(this.#persistTimer);
    this.#persistTimer = setTimeout(() => this.#writeSettingsStore(), PersistMs);
  }

  // --- The commands (commands.md: `settings.set`, `canvas.set`, `canvas.set-backend`, `history.*`, `storage.*`) ---

  #register() {
    const { plugin } = this;
    const ok = (changed = true): CommandResult => ({ ok: true, changed });
    plugin.register('settings.set', (patch: Record<string, Record<string, any>>) => {
      const next: Prefs = { ...this.prefs.value };
      let changed = false;
      for (const [area, values] of Object.entries(patch)) {
        if (!next[area]) {
          return {
            ok: false,
            class: 'invalid',
            message: `Unknown settings area '${area}'.`,
            hint: `The areas are ${Object.keys(next).join(', ')}.`,
          } as CommandResult;
        }
        const merged = merge(next[area], values);
        if (!same(merged, next[area])) changed = true;
        next[area] = merged;
      }
      // "Already so" changes nothing (F-SET-2). No undo step: a preference is not the document.
      if (changed) {
        this.prefs.set(next);
        this.#persistLater();
      }
      return ok(changed);
    });
    plugin.register('canvas.set', (a: { view?: string; look: Record<string, Record<string, any>> }) => {
      const before = this.#beforeEdit ?? this.look.value;
      this.#beforeEdit = undefined;
      const next: Look = { ...this.look.value };
      for (const [section, values] of Object.entries(a.look)) next[section] = merge(next[section], values);
      if (same(next, before)) return ok(false);
      const section = lookSections.find((s) => s.id === Object.keys(a.look)[0]) as Area;
      const keys = Object.keys(Object.values(a.look)[0]);
      const label = keys.map((k) => labelOf(section.params, k)).join(', ');
      this.look.set(next);
      this.past.set([...this.past.value.slice(-49), { label, look: before }]);
      this.future.set([]);
      return ok();
    });
    plugin.register('canvas.set-backend', (a: { backend: string }) => {
      // The fake device cannot make WebGPU: the choice snaps back (F-CANVAS-6), the scene is kept.
      if (a.backend === 'webgpu') {
        this.prefs.set({ ...this.prefs.value });
        this.status.post('WebGPU is not available on this device. Still drawing with WebGL 2.', 'warning');
        return {
          ok: false,
          class: 'unavailable',
          message: 'WebGPU is not available on this device.',
          hint: 'Still drawing with WebGL 2.',
        } as CommandResult;
      }
      this.prefs.set({ ...this.prefs.value, renderer: merge(this.prefs.value.renderer, { backend: a.backend }) });
      this.#persistLater();
      return ok();
    });
    plugin.register('history.undo', () => {
      const [step] = this.past.value.slice(-1);
      if (!step) return { ok: false, class: 'unavailable', message: 'Nothing to undo.' } as CommandResult;
      this.future.set([...this.future.value, { label: step.label, look: this.look.value }]);
      this.past.set(this.past.value.slice(0, -1));
      this.look.set(step.look);
      this.status.post(`Undone: ${step.label}`);
      return ok();
    });
    plugin.register('history.redo', () => {
      const [step] = this.future.value.slice(-1);
      if (!step) return { ok: false, class: 'unavailable', message: 'Nothing to redo.' } as CommandResult;
      this.past.set([...this.past.value, { label: step.label, look: this.look.value }]);
      this.future.set(this.future.value.slice(0, -1));
      this.look.set(step.look);
      this.status.post(`Redone: ${step.label}`);
      return ok();
    });
    plugin.register('storage.forget', (a: { store: StoreItem['id'] }) => {
      if (!this.hasStore.value) return { ok: false, class: 'unavailable', message: 'No store.' } as CommandResult;
      const item = this.storage.value.find((s) => s.id === a.store);
      if (!item) return { ok: false, class: 'not-found', message: `Nothing kept in '${a.store}'.` } as CommandResult;
      this.storage.set(this.storage.value.filter((s) => s !== item));
      this.status.post(`Forgot ${item.label.toLowerCase()}`, 'success');
      return ok();
    });
    plugin.register('storage.clear', () => {
      if (!this.hasStore.value) return { ok: false, class: 'unavailable', message: 'No store.' } as CommandResult;
      this.storage.set([]);
      this.status.post('Forgot everything this viewer kept', 'success');
      return ok();
    });
    plugin.register('view.open', (a: { view: 'settings' | 'canvas' }) => {
      this.panel.set(a.view);
      return ok();
    });
  }
}

/** What a person who has used the viewer for a while has kept (persistence.md, the stores). */
function seededStore(): StoreItem[] {
  const now = Date.now();
  const day = 24 * 60 * minute;
  return [
    { id: 'keymap', label: 'Key remaps', count: 2, bytes: 168, at: now - 2 * day },
    { id: 'layout', label: 'Layout', bytes: 412, at: now - 3 * minute },
    { id: 'recents', label: 'Recent entries', count: 12, bytes: 2_300, at: now - 25 * minute },
    { id: 'presets', label: 'Presets', count: 3, bytes: 18_400, at: now - 9 * day },
    { id: 'sessions', label: 'Sessions', count: 2, bytes: 4_400_000, at: now - 4 * 60 * minute },
  ];
}
