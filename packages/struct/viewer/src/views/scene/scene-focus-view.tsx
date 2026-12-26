/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Focus group's inspectors (viewer › Scene › Focus), a chunk loaded when a Focus row is first picked: the focused
// row's (the focus's options as the one form and the surroundings' drawing, with their models; Frame again its action)
// and a recent row's (its facts; Focus again its action).

import { derive, listen, type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { LegendView } from '@molstar/ui/components/legend/color-legend';
import type { TxSent } from '@molstar/ui/commands/transactions';
import { Expandable } from '@molstar/ui/components/expandable/expandable';
import { FormGroup } from '@molstar/ui/components/field/row';
import { ParamsForm } from '@molstar/ui/forms/params/params-form';
import { deepActiveElement, onCleanup, Show } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { PinnedHeader } from '@molstar/ui/components/view/pinned-header';
import { ViewEmpty } from '@molstar/ui/components/view/blocks';
import { ViewRow } from '@molstar/ui/components/view/row';
import type { StructPanelContext } from '../../spec.js';
import { topName } from '../edit-through.js';
import type { EditRunOptions } from '../run-options.js';
import { FocusKey, type RecentFocus, type SceneFocusHost } from './scene-focus.js';
import { RowHeader } from './scene-header.js';
import type { SceneRow } from './scene-row.js';
import type { SceneTreeModel } from './scene-tree.js';

/** The options of `focus.set` the inspector's form edits (its other params name the target). */
const Options = ['surroundings', 'showInteractions', 'frame'] as const;

/**
 * The focus's options as a form (viewer › Scene › Focus): `focus.set`'s own params for them, the current focus's
 * values; a change focuses the same target again with it (the camera stays, plugin › Focus).
 */
export class FocusOptionsModel {
  readonly form: ParamsFormModel;
  readonly #stop: () => void;

  constructor(private readonly host: SceneFocusHost) {
    const def = host.plugin.commands.get('focus.set')!;
    const all = (def.params?.({} as never, {} as never) ?? {}) as PD.Params;
    const params: PD.Params = {};
    for (const k of Options) if (all[k]) params[k] = unwrap(all[k]);
    // beside the surroundings' own switch and drawing, what this number is (viewer › Scene › Focus)
    if (params.surroundings)
      params.surroundings = {
        ...params.surroundings,
        label: 'Radius',
        description: 'What is this near to the focused atoms is their surroundings.',
      };
    const focus = host.plugin.models.focus;
    this.form = new ParamsFormModel(params, (focus.current.value?.options ?? {}) as never, {
      transactions: {
        begin: (path) => {
          const key = topName(path);
          return host.plugin.commands.transactions.begin<unknown>({
            key: `focus/${key}`,
            read: derive(focus.current, (c) => (c?.options as Record<string, unknown> | undefined)?.[key]),
            label: 'Focus',
            send: (value, o) => this.#send(key, value, o),
          });
        },
      },
    });
    this.#stop = listen(focus.current, () => {
      const c = focus.current.value;
      if (c) this.form.load(c.options as never);
    });
  }

  /** The focus as it is when the send goes: its target and its other options kept. */
  #send(key: string, value: unknown, options: EditRunOptions): Promise<TxSent> {
    const c = this.host.plugin.models.focus.current.value;
    if (!c) return Promise.resolve({ ok: false, message: 'Nothing is focused' });
    return this.host.run('focus.set', { target: c.target, ...c.options, [key]: value }, options);
  }

  dispose() {
    this.#stop();
  }
}

/** The focus's surroundings behavior (plugin › Focus › Surroundings), by id: Settings lists it too, generically. */
export const SurroundingsBehavior = 'focus.behavior.surroundings';

/**
 * The surroundings' drawing in the Focus inspector, through the generic behavior commands Settings uses: on or off
 * (`behavior.set-enabled`), its params a form over their definitions (`behavior.params`), a change `behavior.update`.
 * `on` undefined: the composition has no such behavior. The keys are Settings' own (`behavior:<id>/…`): one value.
 */
export class FocusSurroundingsModel {
  readonly on: ReadonlyState<boolean | undefined>;
  /** On or off, as Settings switches it (the person's layer, kept): a row of the options' form. */
  readonly switch: ParamsFormModel<any>;
  /** The form once the params' definitions are read (`behavior.params`: from the engine at the first ask). */
  readonly form: ReadonlyState<ParamsFormModel | undefined>;
  readonly #form = new State<ParamsFormModel | undefined>(undefined);
  readonly #stop: () => void;
  #gone = false;

  constructor(host: SceneFocusHost) {
    const { plugin } = host;
    const info = derive(plugin.models.behaviors, (list) => list.find((b) => b.id === SurroundingsBehavior));
    const { transactions } = plugin.commands;
    const key = `behavior:${SurroundingsBehavior}`;
    this.on = derive([info, transactions.value(`${key}/on`)], (i, asked) =>
      i ? ((asked as boolean | undefined) ?? i.state === 'on') : undefined,
    );
    const shown = PD.Boolean(this.on.value === true, {
      label: 'Show surroundings',
      description: 'Draws what is around the focused atoms, and their interactions.',
    });
    this.switch = new ParamsFormModel({ on: shown }, { on: this.on.value === true } as never, {
      transactions: {
        begin: () =>
          transactions.begin<unknown>({
            key: `${key}/on`,
            read: derive(info, (i) => i?.state === 'on'),
            label: 'Behaviors',
            send: (on, o) => host.run('behavior.set-enabled', { id: SurroundingsBehavior, on }, o),
          }),
      },
    });
    this.form = this.#form.asReadonly;
    void host.run('behavior.params', { id: SurroundingsBehavior }).then((r) => {
      const defs = r.ok ? (r.value as PD.Params | undefined) : undefined;
      const i = info.value;
      if (this.#gone || !defs || !i) return;
      const form = new ParamsFormModel(defs, i.params as never, {
        transactions: {
          begin: (path) => {
            const name = topName(path);
            return transactions.begin<unknown>({
              key: `${key}/params/${name}`,
              read: derive(info, (b) => (b?.params as Record<string, unknown> | undefined)?.[name]),
              equals: sameParam,
              label: 'Behaviors',
              send: (v, o) => host.run('behavior.update', { id: SurroundingsBehavior, params: { [name]: v } }, o),
            });
          },
        },
      });
      this.#form.set(form);
    });
    this.#stop = listen(info, () => {
      const i = info.value;
      if (!i) return;
      this.switch.load({ on: i.state === 'on' } as never);
      this.#form.value?.load(i.params as never);
    });
  }

  dispose() {
    this.#gone = true;
    this.#stop();
  }
}

const sameParam = (a: unknown, b: unknown) => a === b || JSON.stringify(a) === JSON.stringify(b);

/** A command's optional param as the form's: a value always there (the form fills its default). */
const unwrap = (p: PD.Any): PD.Any => ({ ...p, isOptional: false }) as PD.Any;

/**
 * The Focus row's inspector (viewer › Scene › Focus): what is focused, its actions in the header, the focus's
 * options as the one form (each change a `focus.set` of the same target).
 */
export function FocusView(props: { tree: SceneTreeModel; ctx: StructPanelContext; run: SceneFocusHost['run'] }) {
  const options = new FocusOptionsModel({ plugin: props.ctx.plugin, run: props.run });
  onCleanup(() => options.dispose());
  const row: SceneRow = { type: 'focus', key: FocusKey, level: 1, expandable: false, focus: 'current' };
  // made by a keyboard's Focus again in a recent row's inspector: the focus to this header's first action (dom §7)
  const claim = !!deepActiveElement()?.closest('[data-scene-recent-focus]');
  return (
    <PinnedHeader
      header={
        <div
          ref={(el: HTMLElement) => {
            if (claim) queueMicrotask(() => el.querySelector<HTMLElement>('[data-scene-actions] button')?.focus());
          }}
        >
          <RowHeader tree={props.tree} row={row} />
        </div>
      }
    >
      {/* the focus's options and its surroundings' params on one pair of columns (viewer › Layout L2) */}
      <FormGroup>
        <ParamsForm form={options.form} units={{ surroundings: 'Å' }} />
        <FocusSurroundings ctx={props.ctx} run={props.run} />
      </FormGroup>
    </PinnedHeader>
  );
}

/** A target's size in words ("1 residue · 22 atoms"); none for one that resolves to nothing now. */
function sizeOf(plugin: StructPanelContext['plugin'], target: RecentFocus['target']): string {
  try {
    const n = plugin.targets.resolve(target).count;
    const many = (k: number, one: string) => `${k.toLocaleString('en-US')} ${one}${k === 1 ? '' : 's'}`;
    return `${many(n.residues, 'residue')} · ${many(n.atoms, 'atom')}`;
  } catch {
    // a structure gone between the pick and the read: the row goes with it (EC-37)
    return '';
  }
}

/**
 * A recent row's inspector (viewer › Scene › Focus): its name (as it reads now), what it addressed (the target printed,
 * its size) and Focus again, by the target's key (its place in the history asked when run), the action a click on the
 * row never runs. Pressed while the focus is in the inspector, the focus goes to the focused row's inspector's first
 * action once drawn (dom §7).
 */
export function RecentFocusView(props: { tree: SceneTreeModel; ctx: StructPanelContext; recentKey: string }) {
  const focus = props.tree.focus!;
  const r = focus.recentOf(props.recentKey);
  if (!r) return <ViewEmpty>No longer recent.</ViewEmpty>;
  const { plugin } = props.ctx;
  const row: SceneRow = { type: 'focus', key: r.key, level: 2, expandable: false, focus: 'recent', recent: r };
  return (
    <div data-scene-recent-focus="" style="display: contents;">
      <PinnedHeader header={<RowHeader tree={props.tree} row={row} description="Recent focus" />}>
        <div data-scene-recent-facts="">
          <ViewRow label={plugin.targets.print(r.target) || r.label} description={sizeOf(plugin, r.target)} />
        </div>
      </PinnedHeader>
    </div>
  );
}

/**
 * The surroundings' drawing (viewer › Scene › Focus): its switch, a row of the options above; while on, v5's params in
 * one fold. Both through the generic behavior commands Settings uses.
 */
function FocusSurroundings(props: { ctx: StructPanelContext; run: SceneFocusHost['run'] }) {
  const model = new FocusSurroundingsModel({ plugin: props.ctx.plugin, run: props.run });
  onCleanup(() => model.dispose());
  return (
    <Show when={derive(model.on, (on) => on !== undefined)}>
      {() => (
        <>
          <ParamsForm form={model.switch} />
          <Show when={derive(model.on, (on) => on === true)}>
            {() => (
              <Expandable variant="concise" title="How they are drawn">
                {() => <Show when={model.form}>{(form) => <ParamsForm form={form} legend={LegendView} />}</Show>}
              </Expandable>
            )}
          </Show>
        </>
      )}
    </Show>
  );
}
