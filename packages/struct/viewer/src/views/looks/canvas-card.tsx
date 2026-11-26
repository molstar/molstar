/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The canvas settings card (viewer › Looks › Canvas settings): `CanvasCardModel`'s sections as expandable wells, each
// look section the one form of its params; This device folded, marked (a preference: no undo, not saved); extensions'
// `canvas-section` parts after. The shell's card chrome holds the title, Close and Back. A chunk of its own, loaded at
// the card's first open (`canvas-card-view.ts`): the app's start carries none of it.

import { For, onCleanup, domView } from '@molstar/ui/dom';
import { Expandable, ExpandableList } from '@molstar/ui/components/expandable/expandable';
import { FormGroup, ParamsForm } from '@molstar/ui/components/params/params-form';
import { SectionList } from '@molstar/ui/shell/section-list';
import { ViewHeading, ViewStack } from '@molstar/ui/shell/view-frame';
import type { StructViewContext } from '../../spec.js';
import { type CanvasCardForm, CanvasCardModel, type CanvasCardSection } from './canvas-card-model.js';

function Forms(props: { model: CanvasCardModel; section: CanvasCardSection }) {
  const { model } = props;
  // a press is a gesture until its release (a slider's drag: one undo step); the focus in a form holds what comes
  // from elsewhere (EC-42)
  const begin = () => {
    model.beginGesture();
    const end = () => {
      window.removeEventListener('pointerup', end, true);
      window.removeEventListener('pointercancel', end, true);
      model.endGesture();
    };
    window.addEventListener('pointerup', end, true);
    window.addEventListener('pointercancel', end, true);
  };
  // a section's forms on one pair of columns (viewer › Visual language › Layout, L2), each titled by ui's heading on the
  // text column (L1) where the section has several
  const one = (f: CanvasCardForm, titled: boolean) => (
    <>
      {titled ? <ViewHeading>{f.title}</ViewHeading> : null}
      <ParamsForm form={f.form} />
    </>
  );
  return (
    <div
      onPointerDown={begin}
      onFocusIn={() => model.setEditing(true)}
      onFocusOut={(e: FocusEvent) => {
        if (!(e.currentTarget as HTMLElement).contains(e.relatedTarget as Node | null)) model.setEditing(false);
      }}
    >
      <FormGroup>
        {props.section.device ? (
          <div class="msui-block" data-canvas-device-note="">
            This device: neither undone nor saved in a session.
          </div>
        ) : null}
        {props.section.forms.map((f) => one(f, props.section.forms.length > 1))}
      </FormGroup>
    </div>
  );
}

/** The card's view, drawn: a chunk of its own (`CanvasCardView` loads it at the card's first open). */
export const CanvasCard = domView<StructViewContext>(({ ctx }) => {
  const model = new CanvasCardModel(ctx.plugin);
  onCleanup(() => model.dispose());
  return (
    <ViewStack>
      <ExpandableList>
        <For each={model.sections} by={(s) => s.id}>
          {(section) => (
            <Expandable
              title={section.title}
              open={section.open}
              trailing={
                section.device ? (
                  <span data-canvas-device="" title="This device" aria-label="This device">
                    ⌁
                  </span>
                ) : undefined
              }
            >
              {() => <Forms model={model} section={section} />}
            </Expandable>
          )}
        </For>
      </ExpandableList>
      <SectionList shell={ctx.shell} slot="canvas-section" ctx={ctx} collapsed />
    </ViewStack>
  );
});
