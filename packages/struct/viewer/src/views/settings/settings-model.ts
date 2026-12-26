/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The Settings view's model (viewer › Settings), with no DOM: the preferences as grouped forms by intent (Appearance
// over the `layout` area; Camera controls, Performance, Advanced over the device's), the behaviors from `behavior.list` grouped by
// category through the generic `behavior.*` commands, the Storage view over `storage.*`, and one search over all of
// them. Every edit is a command run as the person's. The device's rows are what the canvas draws (`canvas-drawn.ts`):
// a pass it does not compose hidden, what the device cannot draw disabled with why, the display range in effect said;
// the groups made again where their rows change.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { searchParams } from '@molstar/ui/forms/params/params-form';
import { searchRest } from '@molstar/ui/forms/params/params-search';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import type { BehaviorInfo, StructPlugin } from '@molstar/struct-plugin';
import { DeviceParams } from '@molstar/struct-plugin/features/canvas/device';
import type { StoredRow } from '@molstar/struct-plugin/persistence/stores';
import { ThemeLabels, ThemeNames } from '@molstar/ui/styles/theme';
import { MessageSeconds, messageSeconds } from '../../status.js';
import { deviceEdit, deviceValues, settingEdit, topName } from '../edit-through.js';
import { deviceParamsOf, disableDevice, displayRangeHelp, drawnParamsKey } from '../looks/canvas-drawn.js';
import type { HostHelp } from '@molstar/ui/forms/params/help';
import { asPerson, type EditRunOptions } from '../run-options.js';

/** A group of preferences: its title, the area it is kept in, its form. */
export interface SettingsFormGroup {
  readonly id: string;
  readonly title: string;
  /** `device`: marked "This device" (neither undone nor saved in a session). */
  readonly area: 'layout' | 'device';
  readonly form: ParamsFormModel<any>;
}

/** The device's settings by intent (viewer › Settings): which keys each group holds. */
export const DeviceSettingsGroups: readonly (readonly [id: string, title: string, keys: readonly string[]])[] = [
  [
    'camera',
    'Camera controls',
    ['animate', 'rotateSpeed', 'zoomSpeed', 'trackball', 'cameraHelper', 'cameraReset', 'manualReset', 'reducedMotion'],
  ],
  [
    'performance',
    'Performance',
    [
      'pixelScale',
      'resolutionMode',
      'pickScale',
      'multiSample',
      'sharpening',
      'transparency',
      'hiZ',
      'illuminationBudget',
      'illuminationPace',
      'postprocessing',
      'dpoitIterations',
      'volumeResolutionScale',
      'rendering',
      'frameRateCap',
      'renderWhileHidden',
    ],
  ],
  [
    'advanced',
    'Advanced',
    [
      'backend',
      'powerPreference',
      'displayRange',
      'checkeredTransparentBackground',
      'pickPadding',
      'pickingAlphaThreshold',
      'userInteractionReleaseMs',
      'stats',
      'interaction',
      'viewport',
      'xr',
      'xrView',
      'pointer',
      'stereo',
      'stereoCamera',
    ],
  ],
];

/** Appearance: the viewer's own preferences, kept in `layout` (its theme, its legends, how long a message stays). */
export const AppearanceParams = {
  theme: PD.Select(
    'auto',
    ThemeNames.map((t) => [t, ThemeLabels[t]] as [string, string]),
    { label: 'Theme', description: 'The viewer’s colors; Auto follows the system' },
  ),
  legends: PD.Boolean(true, { label: 'Legends', description: 'The color themes in use, over the canvas' }),
  messageSeconds: PD.Numeric(
    MessageSeconds.default,
    { min: MessageSeconds.min, max: MessageSeconds.max, step: 1 },
    { label: 'Messages', description: 'Seconds a message stays at the foot; held while pointed at or focused' },
  ),
};

/** A behavior's row: its switch (a one-row form: label, description), what it runs on, its params folded (lazy). */
export interface BehaviorRow {
  readonly id: string;
  readonly info: ReadonlyState<BehaviorInfo>;
  readonly switch: ParamsFormModel<any>;
  /** "Runs on: a load, the camera" */
  readonly runsOn: string;
}

/** A category of behaviors (its title: the category, capitalized; one case-insensitive group). */
export interface BehaviorGroup {
  readonly id: string;
  readonly title: string;
  /** Its behaviors now: one registered later into the category joins, one removed goes. */
  readonly rows: ReadonlyState<readonly BehaviorRow[]>;
}

export interface SettingsViewOptions {
  /** The behaviors listed first, in this order (`viewerSpec.settings.behaviorsFirst`). */
  readonly behaviorsFirst?: readonly string[];
  /** What the page keeps beside the plugin's stores (`StructViewerOptions.kept`): Storage lists it. */
  readonly kept?: ReadonlyState<readonly KeptItem[]>;
}

/**
 * An item the page keeps between visits beside the plugin's stores (viewer › Settings, Storage): the app's own (a
 * theme in the browser's storage), named and valued as Storage lists it ("Theme · Dark"), and how to forget it (the
 * page then shows what it would without it).
 */
export interface KeptItem {
  readonly name: string;
  readonly value: string;
  forget(): void | Promise<void>;
}

const NoKept = new State<readonly KeptItem[]>([]).asReadonly;

const titleCase = (s: string) => (s ? s[0].toUpperCase() + s.slice(1) : s);

/** What a trigger is, in words. */
function triggerText(t: BehaviorInfo['triggers'][number]): string {
  if ('event' in t) return t.event === 'loaded' ? 'a load' : t.event;
  if ('state' in t) return `the ${t.state}`;
  if ('gesture' in t) return t.gesture === '*' ? 'every gesture' : t.gesture;
  return t.key === '*' ? 'every key' : `keys (${t.key})`;
}

/** Whether `q`'s words are all in `text` (the search's words, normalized). */
const takes = (text: string, q: string) => !searchRest(text, q);

/** Whether the search `t` takes a behavior: its category, label, description or id. */
function behaviorTakes(t: string, group: BehaviorGroup, i: BehaviorInfo) {
  const q = t.trim().toLowerCase().replace(/\s+/g, ' ');
  return !q || takes(`${group.title} behaviors ${i.label} ${i.description ?? ''} ${i.id}`, q);
}

export class SettingsViewModel {
  /** The search text: every group, behavior and stored row filtered by it. */
  readonly query = new State('');
  readonly #groups: State<readonly SettingsFormGroup[]>;
  readonly #behaviors = new State<readonly BehaviorGroup[]>([]);
  readonly behaviors: ReadonlyState<readonly BehaviorGroup[]> = this.#behaviors.asReadonly;
  /** What this viewer keeps (`storage.list`); `none`: it keeps nothing between visits. */
  readonly storage = new State<readonly StoredRow[] | 'none' | undefined>(undefined);
  /** What the page keeps beside it (the app's: its theme), followed. */
  readonly kept: ReadonlyState<readonly KeptItem[]>;
  /**
   * Nothing kept anywhere: no store that keeps between visits and nothing the page keeps ("This viewer keeps nothing
   * between visits").
   */
  readonly keepsNothing: ReadonlyState<boolean>;
  /** Forget everything asks once, inline: true while it asks. */
  readonly confirming = new State(false);
  readonly #rows = new Map<string, BehaviorRow>();
  readonly #params = new Map<string, Promise<ParamsFormModel | undefined | { readonly failed: string }>>();
  readonly #subs: { unsubscribe(): void }[] = [];

  constructor(
    private readonly plugin: StructPlugin,
    options: SettingsViewOptions = {},
  ) {
    this.kept = options.kept ?? NoKept;
    this.forgetsAll = derive([this.storage, this.kept], (rows, kept) => {
      const own = kept.map((k) => k.name.toLowerCase()).join(', ');
      if (!plugin.models.settings.keeps) return `Forgets what this browser keeps: ${own}`;
      return own
        ? `Forgets everything this viewer keeps, and what this browser keeps: ${own}`
        : 'Forgets everything this viewer keeps';
    });
    this.keepsNothing = derive([this.storage, this.kept], (rows, kept) => rows === 'none' && kept.length === 0);
    this.storageShown = derive([this.query, this.storage, this.kept], (t, rows, kept) => {
      const q = t.trim().toLowerCase().replace(/\s+/g, ' ');
      if (!q) return true;
      const names = Array.isArray(rows) ? rows.map((r) => `${r.store} ${r.id ?? ''}`).join(' ') : '';
      const own = kept.map((k) => `${k.name} ${k.value}`).join(' ');
      return takes(`storage forget everything kept ${names} ${own}`, q);
    });
    const layout = plugin.models.settings.group('layout');
    const device = plugin.models.settings.device;
    const appearanceValues = () => ({
      theme: typeof layout.value.theme === 'string' ? layout.value.theme : 'auto',
      legends: typeof layout.value.legends === 'boolean' ? layout.value.legends : true,
      messageSeconds: messageSeconds(layout.value),
    });
    // each row's edit a transaction on its setting (`setting:<area>/<key>`)
    const appearance = new ParamsFormModel(AppearanceParams, appearanceValues() as never, {
      transactions: {
        begin: (path) => {
          const key = topName(path);
          return settingEdit(
            plugin,
            'layout',
            key,
            derive(layout, () => (appearanceValues() as never)[key]),
          );
        },
      },
    });
    const all = DeviceParams as unknown as PD.Params;
    const drawn = plugin.models.canvas.drawn;
    const illumination = plugin.models.canvas.look();
    const illuminationOn = () => illumination.value.illumination?.on !== false;
    const deviceGroups = () =>
      DeviceSettingsGroups.map(([id, title, keys]) => {
        const params = deviceParamsOf(Object.fromEntries(keys.map((k) => [k, all[k]])) as PD.Params, drawn.value);
        const values = deviceValues(device.value);
        const form = new ParamsFormModel(params, Object.fromEntries(keys.map((k) => [k, values[k]])) as never, {
          transactions: { begin: (path) => deviceEdit(plugin, topName(path)) },
        });
        disableDevice(form, drawn.value, illuminationOn());
        return { id, title, area: 'device' as const, form, keys };
      });
    let deviceForms = deviceGroups();
    const groups = () => [
      { id: 'appearance', title: 'Appearance', area: 'layout' as const, form: appearance },
      ...deviceForms,
    ];
    this.#groups = new State<readonly SettingsFormGroup[]>(groups());
    // what the canvas draws followed: the device's groups made again where their rows change, their reasons set again
    let drawnKey = drawnParamsKey(drawn.value);
    this.#subs.push(
      drawn.subscribe((d) => {
        const key = drawnParamsKey(d);
        if (key === drawnKey) {
          for (const g of deviceForms) disableDevice(g.form, d, illuminationOn());
          return;
        }
        drawnKey = key;
        deviceForms = deviceGroups();
        this.#groups.set(groups());
      }),
    );
    // Illumination switched: its budget and pace follow
    this.#subs.push(
      illumination.subscribe(() => deviceForms.forEach((g) => disableDevice(g.form, drawn.value, illuminationOn()))),
    );
    // Forget everything's question does not outlive a change of the search
    this.#subs.push(this.query.subscribe(() => this.confirming.set(false)));
    // the forms follow what changed elsewhere (a host, another tab, Forget)
    this.#subs.push(
      layout.subscribe(() => appearance.load(appearanceValues() as never)),
      device.subscribe(() => {
        const values = deviceValues(device.value);
        for (const g of deviceForms) g.form.load(Object.fromEntries(g.keys.map((k) => [k, values[k]])) as never);
      }),
    );
    const first = options.behaviorsFirst ?? [];
    const rank = (id: string) => {
      const i = first.indexOf(id);
      return i < 0 ? first.length : i;
    };
    // a category's group is made once and kept, its rows a state of its own (a view keyed by group keeps it)
    const made = new Map<string, BehaviorGroup & { readonly rows: State<readonly BehaviorRow[]> }>();
    const groupsOf = (list: readonly BehaviorInfo[]) => {
      const byKey = new Map<string, { title: string; ids: string[]; rank: number }>();
      for (const b of list) {
        const key = b.category.toLowerCase();
        let g = byKey.get(key);
        if (!g) byKey.set(key, (g = { title: titleCase(b.category), ids: [], rank: first.length }));
        g.ids.push(b.id);
        g.rank = Math.min(g.rank, rank(b.id));
      }
      // a behavior gone: its row goes too (made again if it comes back)
      const live = new Set(list.map((b) => b.id));
      for (const id of [...this.#rows.keys()]) if (!live.has(id)) this.#rows.delete(id);
      return [...byKey.entries()]
        .sort((a, b) => a[1].rank - b[1].rank)
        .map(([key, g]) => {
          const rows = g.ids.sort((a, b) => rank(a) - rank(b)).map((id) => this.#row(id));
          let group = made.get(key);
          if (!group)
            made.set(key, (group = { id: key, title: g.title, rows: new State<readonly BehaviorRow[]>(rows) }));
          else if (rows.length !== group.rows.value.length || rows.some((r, k) => r !== group!.rows.value[k]))
            group.rows.set(rows);
          return group!;
        });
    };
    // a subscription, not a derive: the groups' rows are states set as the list changes
    this.#subs.push(plugin.models.behaviors.subscribe((list) => this.#behaviors.set(groupsOf(list))));
    this.behaviorsShown = derive([this.query, this.behaviors, plugin.models.behaviors], (t, groups) =>
      groups.some((g) => g.rows.value.some((r) => behaviorTakes(t, g, r.info.value))),
    );
  }

  /** The preferences' groups: Appearance, then the device's (made again as what the canvas draws changes them). */
  get groups(): readonly SettingsFormGroup[] {
    return this.#groups.value;
  }

  /** A device row's help over its param's own: the display range's says what is in effect, followed in place. */
  help(path: string, param: PD.Any): HostHelp | undefined {
    return displayRangeHelp(this.plugin.models.canvas.drawn, path, param);
  }

  /** `groups`, followed: what a view draws. */
  get groupList(): ReadonlyState<readonly SettingsFormGroup[]> {
    return this.#groups.asReadonly;
  }

  /** A behavior's row, made once and kept (its switch follows the list). */
  #row(id: string): BehaviorRow {
    let row = this.#rows.get(id);
    if (row) return row;
    // its last info while it is gone (a view still holding the row reads no undefined)
    let last: BehaviorInfo | undefined;
    const info = derive(this.plugin.models.behaviors, (l) => (last = l.find((b) => b.id === id) ?? last)!);
    const b = info.value;
    // on while enabled (a behavior not registered yet is still on: its state is `off` until it is), off when it failed:
    // its switch tries again
    const on = (i: BehaviorInfo) => i.enabled && i.state !== 'failed';
    const params = { on: PD.Boolean(on(b), { label: b.label, description: b.description ?? '' }) };
    const form = new ParamsFormModel(params, { on: on(b) } as never, {
      transactions: {
        begin: () =>
          this.plugin.commands.transactions.begin<unknown>({
            key: `behavior:${id}/on`,
            read: derive(info, on),
            label: 'Behaviors',
            send: (v, o) => this.#run('behavior.set-enabled', { id, on: v }, o),
          }),
      },
    });
    this.#subs.push(info.subscribe((i) => i && form.load({ on: on(i) } as never)));
    row = { id, info, switch: form, runsOn: b.triggers.map(triggerText).join(', ') };
    this.#rows.set(id, row);
    return row;
  }

  #run(id: string, args: object, options?: EditRunOptions) {
    return asPerson(this.plugin)(id, args, options);
  }

  /** A behavior on or off (`behavior.set-enabled`); a failed one's switch tries it again. */
  setEnabled(id: string, on: boolean) {
    return this.#run('behavior.set-enabled', { id, on });
  }

  /** A behavior's kept layer forgotten (`behavior.reset`): back to the page's, else the composition's. */
  reset(id: string) {
    return this.#run('behavior.reset', { id });
  }

  /** Whether the person's layer changes a behavior (Reset shows then): what the page set up is no change. */
  changed(info: BehaviorInfo): boolean {
    return (
      info.enabled !== info.defaults.enabled || JSON.stringify(info.params) !== JSON.stringify(info.defaults.params)
    );
  }

  /**
   * A behavior's params' form, asked at its first unfold (`behavior.params`: read from the engine then); an edit is one
   * `behavior.update` with the changed param. None when it has no params.
   */
  paramsOf(id: string): Promise<ParamsFormModel | undefined | { readonly failed: string }> {
    let p = this.#params.get(id);
    if (!p) {
      p = this.#run('behavior.params', { id }).then((r) => {
        // a failed read is not kept: the next unfold (Try again) asks again
        if (!r.ok) {
          this.#params.delete(id);
          return { failed: r.message };
        }
        const params = r.value as PD.Params | undefined;
        if (!params || !Object.keys(params).length) return undefined;
        const info = this.#row(id).info;
        const values = { ...PD.getDefaultValues(params), ...(info.value.params as object) };
        const form = new ParamsFormModel(params, values as never, {
          // each param's edit a transaction: the changed param only, a patch over its layers (the rest as composed)
          transactions: {
            begin: (path) => {
              const key = topName(path);
              return this.plugin.commands.transactions.begin<unknown>({
                key: `behavior:${id}/params/${key}`,
                read: derive(info, (i) => (i.params as Record<string, unknown> | undefined)?.[key]),
                equals: (a, b) => a === b || JSON.stringify(a) === JSON.stringify(b),
                label: 'Behaviors',
                send: (v, o) => this.#run('behavior.update', { id, params: { [key]: v } }, o),
              });
            },
          },
        });
        this.#subs.push(
          info.subscribe((i) => i && form.load({ ...PD.getDefaultValues(params), ...(i.params as object) } as never)),
        );
        return form;
      });
      this.#params.set(id, p);
    }
    return p;
  }

  /** Whether a group shows under the search: its title takes some words, its rows the rest. */
  groupSearch(group: SettingsFormGroup) {
    return derive([this.query, group.form.values], (t, values) =>
      searchParams(group.form.params, t, { values, scope: group.title }),
    );
  }

  /** Whether a behavior shows under the search: its category, label and description take every word. */
  behaviorShown(group: BehaviorGroup, row: BehaviorRow): ReadonlyState<boolean> {
    return derive([this.query, row.info], (t, i) => behaviorTakes(t, group, i));
  }

  /** How many of a category's behaviors the search shows: none, its heading goes too. */
  groupShown(group: BehaviorGroup): ReadonlyState<number> {
    return derive(
      [this.query, group.rows, this.plugin.models.behaviors],
      (t, rows) => rows.filter((r) => behaviorTakes(t, group, r.info.value)).length,
    );
  }

  /** Whether any behavior shows under the search: none, the Behaviors section goes. */
  readonly behaviorsShown: ReadonlyState<boolean>;
  /** Whether the Storage view shows under the search (its title, a store's name). */
  readonly storageShown: ReadonlyState<boolean>;

  /** What this viewer keeps, read again (`storage.list`). */
  async refreshStorage(): Promise<void> {
    const r = await this.#run('storage.list', {});
    if (!r.ok) return;
    // no store that keeps between visits composed (the settings model says): what it holds is the visit's only
    // (or nothing kept by the host's choice, and nothing left from before)
    const { keeps, keepsAny } = this.plugin.models.settings;
    const rows = r.value as readonly StoredRow[];
    this.storage.set(keeps && (keepsAny || rows.length) ? rows : 'none');
    // a list read again (a reload, after a Forget) asks again before Forget everything
    this.confirming.set(false);
  }

  /**
   * What Forget everything forgets, in words (its help): the page's items by name, and the viewer's stores where one
   * keeps; without a store that keeps, the page's items alone.
   */
  readonly forgetsAll: ReadonlyState<string>;

  /** Forget an item the page keeps (its own forget): no question asked. */
  async forgetKept(item: KeptItem): Promise<string> {
    await item.forget();
    return `Forgot ${item.name.toLowerCase()}`;
  }

  /**
   * Forget one store, or one item of it (`storage.forget`): no question asked. What it did; nothing when it was refused
   * (the status line says that: a person's run).
   */
  async forget(row: StoredRow): Promise<string> {
    const r = await this.#run('storage.forget', { store: row.store, ...(row.id ? { id: row.id } : {}) });
    await this.refreshStorage();
    return r.ok ? (r.message ?? 'Forgot') : '';
  }

  /** Forget everything: the first press asks (inline, once), the second forgets (`storage.clear { confirm }`). */
  async forgetEverything(): Promise<string | undefined> {
    // a press while it forgets does nothing (never a second clear, never a question left open)
    if (this.#clearing) return undefined;
    if (!this.confirming.value) {
      this.confirming.set(true);
      return undefined;
    }
    this.confirming.set(false);
    this.#clearing = true;
    try {
      // the page's too: everything kept between visits
      for (const item of this.kept.value) await item.forget();
      // no store that keeps: what the plugin holds is this visit's only, never cleared here (the page's items alone)
      // the settings model says (as `refreshStorage` reads it), never the list, which may not be loaded yet
      if (!this.plugin.models.settings.keeps) {
        await this.refreshStorage();
        return 'Forgot what this browser kept';
      }
      const r = await this.#run('storage.clear', { confirm: true });
      await this.refreshStorage();
      return r.ok ? (r.message ?? 'Forgot everything') : '';
    } finally {
      this.#clearing = false;
    }
  }

  /** The question withdrawn (Storage folded, the search changed): a later press asks again. */
  cancelForget() {
    this.confirming.set(false);
  }

  #clearing = false;

  dispose() {
    for (const s of this.#subs.splice(0)) s.unsubscribe();
  }
}
