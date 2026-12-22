/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Animation panel (viewer › Animation): Play (the animation, its params, Play and Stop) and Wiggle (mode,
// amplitude, Apply and Clear), each a well. Its state is `AnimationModel`'s; every action a command, its failure said
// on the status line. A chunk of its own (`animation-tab.ts`).

import { derive } from '@molstar/core/reactive';
import { ActionFooter } from '@molstar/ui/components/action-footer/action-footer';
import { Expandable, ExpandableList } from '@molstar/ui/components/expandable/expandable';
import { FormGroup } from '@molstar/ui/components/field/row';
import { ParamsForm } from '@molstar/ui/forms/params/params-form';
import { domView, Show } from '@molstar/ui/dom';
import { ViewStack } from '@molstar/ui/components/view/blocks';
import type { StructResult } from '@molstar/struct-plugin';
import type { StructViewContext } from '../../spec.js';
import { ChoiceRow } from '@molstar/ui/components/field/choice-row';
import { type AnimationId, AnimationModel } from './animation-model.js';

export const AnimationPanel = domView<StructViewContext>(({ ctx }) => {
  const { plugin, viewer } = ctx;
  const model = new AnimationModel(plugin);
  // a refusal (nothing to play, no structure) said once on the status line
  const said = (p: Promise<StructResult | undefined>) =>
    void p.then((r) => r && !r.ok && viewer.status.post(r.message));
  const playing = derive(model.playing, (p) => (p ? model.choice(p).title : undefined));
  return (
    <ViewStack>
      <ExpandableList>
        <div data-animation-part="play">
          <Expandable
            title="Play"
            open
            footer={() => (
              <ActionFooter
                label="Play"
                busy={model.busy}
                info={derive(playing, (p) => (p ? `Playing: ${p}` : ''))}
                secondary={{ label: 'Stop', onClick: () => said(model.stop()) }}
                onApply={() => said(model.play())}
              />
            )}
          >
            {() => (
              <FormGroup>
                <ChoiceRow
                  inset
                  label="Animation"
                  options={model.choices.map((c) => [c.id, c.title] as const)}
                  value={model.picked}
                  onChange={(v) => model.picked.set(v as AnimationId)}
                />
                <Show when={model.picked}>{(id) => <ParamsForm form={model.choice(id as AnimationId).form} />}</Show>
              </FormGroup>
            )}
          </Expandable>
        </div>
        <div data-animation-part="wiggle">
          <Expandable
            title="Wiggle"
            open
            footer={() => (
              <ActionFooter
                label="Apply"
                busy={model.busy}
                onReset={() => model.wiggle.reset()}
                secondary={{ label: 'Clear', onClick: () => said(model.clearWiggle()) }}
                onApply={() => said(model.applyWiggle())}
              />
            )}
          >
            {() => <ParamsForm form={model.wiggle} />}
          </Expandable>
        </div>
      </ExpandableList>
    </ViewStack>
  );
});
