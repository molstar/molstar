/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Animation (viewer › Animation): the animation, its params, Play and Stop, in the lower half of Scene or as a view of
// its own (an app's tab). Its state is `AnimationModel`'s; every action a command, its failure said on the status line.
// A chunk of its own (`animation-tab.ts`).

import { derive } from '@molstar/core/reactive';
import { ActionFooter } from '@molstar/ui/components/action-footer/action-footer';
import { Button } from '@molstar/ui/components/button/button';
import { ChoiceRow } from '@molstar/ui/components/field/choice-row';
import { FormGroup } from '@molstar/ui/components/field/row';
import { ViewStack, viewPart } from '@molstar/ui/components/view/blocks';
import { PinnedHeader } from '@molstar/ui/components/view/pinned-header';
import { ViewRow } from '@molstar/ui/components/view/row';
import { domView, onCleanup, Show } from '@molstar/ui/dom';
import { ParamsForm } from '@molstar/ui/forms/params/params-form';
import type { StructViewContext } from '../../spec.js';
import { type AnimationId, AnimationModel } from './animation-model.js';

export { AnimationModel } from './animation-model.js';

function AnimationForm(props: { model: AnimationModel }) {
  const { model } = props;
  return (
    <FormGroup>
      <ChoiceRow
        inset
        label="Animation"
        options={model.choices.map((c) => [c.id, c.title] as const)}
        value={model.picked}
        onChange={(v) => model.picked.set(v as AnimationId)}
      />
      <Show when={model.shown}>{(c) => <ParamsForm form={c.form} />}</Show>
    </FormGroup>
  );
}

function PlayFooter(props: { model: AnimationModel }) {
  const { model } = props;
  return (
    <ActionFooter
      action={model.starting}
      info={derive(model.playing, (p) => (p ? `Playing: ${model.choice(p).title}` : ''))}
      secondary={model.stopping}
    />
  );
}

/** Animation in the inspector's place (viewer › Scene › Inspector): its form scrolls, Play and Stop stay in sight. */
export function AnimationPart(props: { model: AnimationModel; onClose(): void }) {
  return (
    <section aria-label="Animation" data-scene-animation="" {...viewPart(true)} style="box-sizing: border-box;">
      <PinnedHeader
        header={
          <ViewRow
            icon="clapperboard"
            label="Animation"
            trailing={
              // by touch there is no Escape (`CloseInspector`)
              <span data-scene-close="">
                <Button variant="ghost" size="xs" icon="x" title="Close Animation" onClick={props.onClose} />
              </span>
            }
          />
        }
      >
        <AnimationForm model={props.model} />
      </PinnedHeader>
      <PlayFooter model={props.model} />
    </section>
  );
}

/** Animation as a view of its own: an app's tab (viewer › Animation). */
export const AnimationPanel = domView<StructViewContext>(({ ctx }) => {
  // a refusal (nothing to play, no structure) is the status line's: its runs are a person's
  const model = new AnimationModel(ctx.plugin);
  onCleanup(() => model.dispose());
  return (
    <ViewStack>
      <div data-animation-part="play">
        <AnimationForm model={model} />
        <PlayFooter model={model} />
      </div>
    </ViewStack>
  );
});
