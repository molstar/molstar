/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Move's body (viewer › Selection › Panel, Move): the models when several (one compact picker grouped by kind, however
// many are loaded), the model
// shown with Move by hand (its handles: the move tool, pressed while on), its pose as numbers (position, turn: each a
// transaction), Reset and Done. All state is `MoveSectionModel`'s.

import { derive } from '@molstar/core/reactive';
import { ActionToolbar, passFocus } from '@molstar/ui/components/button/button';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { Select, type SelectOption } from '@molstar/ui/components/select/select';
import { Show } from '@molstar/ui/dom';
import { ViewEmpty } from '@molstar/ui/components/view/blocks';
import { ViewRow } from '@molstar/ui/components/view/row';
import type { MoveInfo } from '@molstar/struct-plugin/default';
import type { MoveSectionModel } from './move-model.js';

const sameJson = (a: unknown, b: unknown) => JSON.stringify(a) === JSON.stringify(b);

/** The picker's options: each model by its name, grouped by its kind (a structure's components as "Ligand of 1TQN"). */
function pickerOptions(models: readonly MoveInfo[], labels: ReadonlyMap<string, string>): SelectOption[] {
  return models.map((m) => [m.ref, labels.get(m.ref) ?? m.label, MoveKindGroups[m.kind]] as const);
}

const MoveKindGroups: Readonly<Record<MoveInfo['kind'], string>> = {
  structure: 'Structures',
  component: 'Components',
  shape: 'Shapes',
  volume: 'Volumes',
  particles: 'Particle lists',
};

/** The pose's form: each row's edit a transaction (a Turn dragged: live, one step at its release). */
function PoseForm(props: { model: MoveSectionModel }) {
  return (
    <div data-move-form="">
      <ParamsForm form={props.model.pose} />
    </div>
  );
}

export function MoveBody(props: { model: MoveSectionModel }) {
  const { model } = props;
  const several = derive(model.models, (m) => m.length > 1);
  return (
    <>
      <Show when={model.empty}>{(why) => <ViewEmpty>{why}</ViewEmpty>}</Show>
      <Show when={several}>
        {() => (
          <div class="msui-block" data-move-models="">
            {/* one compact picker, however many are loaded: grouped by kind (a structure's components under
                Components), the model shown its value; remade only when the list's names or kinds change */}
            <Show when={derive([model.models, model.labels], pickerOptions, sameJson)}>
              {(options) => (
                <Select
                  options={options}
                  value={derive(model.shownRef, (r) => r ?? '')}
                  onChange={(ref) => void model.pick(ref)}
                  title="What moves"
                />
              )}
            </Show>
          </div>
        )}
      </Show>
      {/* keyed by the model's ref: a pose's edit never makes the body (or the slider under the pointer) again */}
      <Show when={model.shownRef}>
        {() => {
          let moveBar: HTMLElement | undefined;
          return (
            <>
              <ViewRow
                plain
                label={derive([model.shown, model.labels], (s, l) => (s ? (l.get(s.ref) ?? s.label) : ''))}
                description={derive(model.byHand, (b) => (b ? 'its handles on the canvas' : 'where it is'))}
              />
              {
                (moveBar = (
                  <ActionToolbar
                    label="Move"
                    actions={[
                      {
                        id: 'by-hand',
                        label: 'Move by hand',
                        icon: 'move-3d',
                        labelled: true,
                        pressed: model.byHand,
                        tip: 'Move it by hand: drag its arrows and rings on the canvas · Esc stops',
                        run: () => void model.toggleByHand(),
                      },
                      {
                        id: 'reset',
                        label: 'Reset',
                        icon: 'rotate-ccw',
                        labelled: true,
                        run: () => void model.reset(),
                      },
                    ]}
                  />
                ) as HTMLElement)
              }
              <PoseForm model={model} />
              <Show when={model.byHand}>
                {() => (
                  <ActionToolbar
                    label="Move actions"
                    actions={[
                      {
                        id: 'done',
                        label: 'Done',
                        icon: 'check',
                        labelled: true,
                        run: (e) => {
                          // Done goes with the mode: the focus to the mode's own toggle first
                          passFocus(e.currentTarget as Element, () =>
                            moveBar?.querySelector<HTMLElement>('[data-action="by-hand"]'),
                          );
                          void model.done();
                        },
                      },
                    ]}
                  />
                )}
              </Show>
            </>
          );
        }}
      </Show>
    </>
  );
}
