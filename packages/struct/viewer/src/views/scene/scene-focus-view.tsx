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
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ActionFooter } from '@molstar/ui/components/action-footer/action-footer';
import { Button } from '@molstar/ui/components/button/button';
import { Icon } from '@molstar/ui/components/icon/icon';
import { FormGroup, FormGroupSection, ParamsForm } from '@molstar/ui/components/params/params-form';
import { onCleanup, Show } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { PinnedHeader, ViewEmpty, ViewRow } from '@molstar/ui/shell/view-frame';
import type { StructViewContext } from '../../spec.js';
import type { SceneFocusHost } from './scene-focus.js';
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
    const focus = host.plugin.models.focus;
    this.form = new ParamsFormModel(params, (focus.current.value?.options ?? {}) as never, {
      onChange: (next, changed) => this.#set(changed, (next as Record<string, unknown>)[changed]),
    });
    this.#stop = listen(focus.current, () => {
      const c = focus.current.value;
      if (c) this.form.load(c.options as never);
    });
  }

  #set(key: string, value: unknown) {
    const c = this.host.plugin.models.focus.current.value;
    if (!c) return;
    void this.host.run('focus.set', { target: c.target, ...c.options, [key]: value });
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
 * `on` undefined: the composition has no such behavior.
 */
export class FocusSurroundingsModel {
  readonly on: ReadonlyState<boolean | undefined>;
  /** The form once the params' definitions are read (`behavior.params`: from the engine at the first ask). */
  readonly form: ReadonlyState<ParamsFormModel | undefined>;
  readonly #form = new State<ParamsFormModel | undefined>(undefined);
  readonly #stop: () => void;
  #gone = false;

  constructor(private readonly host: SceneFocusHost) {
    const { plugin } = host;
    const info = derive(plugin.models.behaviors, (list) => list.find((b) => b.id === SurroundingsBehavior));
    this.on = derive(info, (i) => (i ? i.state === 'on' : undefined));
    this.form = this.#form.asReadonly;
    void host.run('behavior.params', { id: SurroundingsBehavior }).then((r) => {
      const defs = r.ok ? (r.value as PD.Params | undefined) : undefined;
      const i = info.value;
      if (this.#gone || !defs || !i) return;
      const form = new ParamsFormModel(defs, i.params as never, {
        onChange: (next, changed) =>
          void host.run('behavior.update', {
            id: SurroundingsBehavior,
            params: { [changed]: (next as Record<string, unknown>)[changed] },
          }),
      });
      this.#form.set(form);
    });
    this.#stop = listen(info, () => {
      const i = info.value;
      const form = this.#form.value;
      if (i && form) form.load(i.params as never);
    });
  }

  /** On or off, as Settings switches it (the person's layer, kept). */
  set(on: boolean) {
    return this.host.run('behavior.set-enabled', { id: SurroundingsBehavior, on });
  }

  dispose() {
    this.#gone = true;
    this.#stop();
  }
}

/** A command's optional param as the form's: a value always there (the form fills its default). */
const unwrap = (p: PD.Any): PD.Any => ({ ...p, isOptional: false }) as PD.Any;

/**
 * The Focus row's inspector (viewer › Scene › Focus): what is focused, Keep this view and Unfocus in the header, the
 * focus's options as the one form (each change a `focus.set` of the same target).
 */
export function FocusView(props: { tree: SceneTreeModel; ctx: StructViewContext; run: SceneFocusHost['run'] }) {
  const options = new FocusOptionsModel({ plugin: props.ctx.plugin, run: props.run });
  onCleanup(() => options.dispose());
  const label = derive(props.tree.focus!.current, (c) => c?.label ?? '');
  return (
    <PinnedHeader
      header={
        <div>
          <ViewRow
            icon="focus"
            label={label}
            description="Focus"
            trailing={
              <>
                {/* Frame again is the footer's action, the rest trail the header as they trail the tree's row */}
                {props.tree
                  .focus!.actions()
                  .filter((a) => a.id !== 'frame')
                  .map((a) => (
                    <Button
                      variant="ghost"
                      size="xs"
                      title={a.label}
                      aria-label={a.label}
                      icon={<Icon name={a.icon!} />}
                      onClick={() => a.run()}
                    />
                  ))}
              </>
            }
          />
        </div>
      }
    >
      {/* the focus's options and its surroundings' params on one pair of columns (viewer › Layout L2) */}
      <FormGroup>
        <ParamsForm form={options.form} units={{ surroundings: 'Å' }} />
        <FocusSurroundings ctx={props.ctx} run={props.run} />
      </FormGroup>
      <ActionFooter label="Frame again" onApply={() => void props.tree.focus!.frame()} />
    </PinnedHeader>
  );
}

/**
 * A recent row's inspector (viewer › Scene › Focus): its name, what it addressed (the target printed, its size) and
 * Focus again, the action a click on the row never runs.
 */
export function RecentFocusView(props: { tree: SceneTreeModel; ctx: StructViewContext; recentKey: string }) {
  const focus = props.tree.focus!;
  const r = focus.recentOf(props.recentKey);
  if (!r) return <ViewEmpty>No longer recent.</ViewEmpty>;
  const { plugin } = props.ctx;
  let size = '';
  try {
    const n = plugin.targets.resolve(r.target).count;
    size = `${n.residues.toLocaleString('en-US')} ${n.residues === 1 ? 'residue' : 'residues'} · ${n.atoms.toLocaleString('en-US')} ${n.atoms === 1 ? 'atom' : 'atoms'}`;
  } catch {
    size = '';
  }
  return (
    <PinnedHeader
      header={
        <div>
          <ViewRow icon="history" label={r.label} description="Recent focus" />
        </div>
      }
    >
      <div data-scene-recent-facts="">
        <ViewRow label={plugin.targets.print(r.target) || r.label} description={size} />
      </div>
      <ActionFooter label="Focus again" onApply={() => void focus.again(r)} />
    </PinnedHeader>
  );
}

/**
 * The surroundings' drawing (viewer › Scene › Focus): on, its switch and v5's params; off, said, with Turn on. Both
 * through the generic behavior commands Settings uses.
 */
function FocusSurroundings(props: { ctx: StructViewContext; run: SceneFocusHost['run'] }) {
  const model = new FocusSurroundingsModel({ plugin: props.ctx.plugin, run: props.run });
  onCleanup(() => model.dispose());
  return (
    <FormGroupSection label="Surroundings">
      {/* the switch first, on or off: always at the top of the section */}
      <ViewRow
        icon="focus"
        label="Surroundings"
        description={derive(model.on, (on) => (on ? 'drawn' : 'off: not drawn'))}
        trailing={
          <Button variant="ghost" size="xs" onClick={() => void model.set(!model.on.value)}>
            {derive(model.on, (on) => (on ? 'Turn off' : 'Turn on'))}
          </Button>
        }
      />
      <Show when={derive(model.on, (on) => on === true)}>
        {() => <Show when={model.form}>{(form) => <ParamsForm form={form} />}</Show>}
      </Show>
    </FormGroupSection>
  );
}
