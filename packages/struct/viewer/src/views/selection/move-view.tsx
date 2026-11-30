/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Move's body (viewer › Selection › Panel, Move): the models when several (a row each, a press shows it), the model
// shown with Move by hand (its handles: the move tool, pressed while on), its pose as numbers (position, turn: each a
// transaction), Reset and Done. All state is `MoveSectionModel`'s.

import { derive } from '@molstar/core/reactive';
import { ActionToolbar, passFocus } from '@molstar/ui/components/button/button';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { For, Show } from '@molstar/ui/dom';
import { ViewEmpty, ViewRow } from '@molstar/ui/shell/view-frame';
import { MoveKindIcons, type MoveSectionModel } from './move-model.js';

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
          <div class="msui-list" data-move-models="">
            <For each={derive(model.models, (l) => l.map((m) => m.ref))} by={(r) => r}>
              {(ref) => {
                const m = derive(model.models, (l) => l.find((x) => x.ref === ref));
                const selected = derive(model.shown, (s) => s?.ref === ref);
                return (
                  <ViewRow
                    role="option"
                    tabIndex={0}
                    data-move-model={ref}
                    aria-selected={derive(selected, (s) => String(s))}
                    icon={MoveKindIcons[m.value?.kind ?? 'structure']}
                    label={derive([m, model.labels], (x, l) => (x ? (l.get(x.ref) ?? x.label) : ''))}
                    description={derive(m, (x) => x?.kind ?? '')}
                    onClick={() => void model.pick(ref)}
                    onKeyDown={(e: KeyboardEvent) => {
                      if (e.key !== 'Enter' && e.key !== ' ') return;
                      e.preventDefault();
                      void model.pick(ref);
                    }}
                  />
                );
              }}
            </For>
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
