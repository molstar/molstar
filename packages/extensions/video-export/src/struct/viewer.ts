/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Export › Animation's view (the package's `_spec`, Viewer part; viewer › Export, Outputs): below the shared frame the
// Image section draws, the animation's form and the footer (the output line, Render greyed with its reason, Saved with
// Save again and ✕). A chunk loaded with the plugin part the first time the Animation side is shown. Written with the
// JSX runtime's `jsx` (a `.ts` module: the package's `./*` export maps `.ts` files only).

import { derive, State } from '@molstar/core/reactive';
import type { ExportOutputContext } from '@molstar/struct-viewer';
import type { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { browserPorts } from '@molstar/struct-viewer/views/export/browser-ports';
import { ActionFooter } from '@molstar/ui/components/action-footer/action-footer';
import { Button } from '@molstar/ui/components/button/button';
import { FormGroup, ParamsForm } from '@molstar/ui/components/params/params-form';
import { domView, onCleanup, Show } from '@molstar/ui/dom';
import { jsx } from '@molstar/ui/dom/jsx-runtime';
import { ViewEmpty, ViewStack } from '@molstar/ui/shell/view-frame';
import { AnimationModel, type AnimationPorts } from './animation-model.js';
import { VideoExportId } from './types.js';

/** The Animation side for `ctx` with `ports` (a test's; the page's download by default). */
export function animationView(ports?: AnimationPorts) {
  return domView<ExportOutputContext>(({ ctx }) => {
    const { plugin, viewer } = ctx;
    const say = (t: string) => t && viewer.status.post(t);
    const model = new State<AnimationModel | undefined>(undefined);
    const failed = new State<string | undefined>(undefined);
    let gone = false;
    void plugin.extensions.load(VideoExportId).then((r) => {
      if (gone) return;
      if (!r.ok) return failed.set(r.message);
      model.set(new AnimationModel(plugin, ports ?? browserPorts()));
    });
    onCleanup(() => {
      gone = true;
      model.value?.dispose();
    });
    return jsx(ViewStack, {
      children: [
        jsx(Show, {
          when: failed,
          children: (m: string) => jsx(ViewEmpty, { children: `Video export could not load: ${m}` }),
        }),
        jsx(Show, { when: model, children: (m: AnimationModel) => body(m, say, ctx.exportFrame) }),
      ],
    });
  });
}

function body(model: AnimationModel, say: (t: string) => void, frame?: ParamsFormModel) {
  const run = (f: () => Promise<string>) => () => void f().then(say, (e: unknown) => say(String(e)));
  const saved = derive(model.footer, (f) => (f.kind === 'saved' ? f.result : undefined));
  return jsx(ViewStack, {
    children: [
      // the shared frame's rows first, then the animation's and Other's: one group, one value column
      jsx(FormGroup, {
        children: [
          frame ? jsx(ParamsForm, { form: frame }) : null,
          jsx(ParamsForm, { form: model.form }),
          jsx(Show, {
            when: model.otherForm,
            children: (form: NonNullable<AnimationModel['otherForm']['value']>) => jsx(ParamsForm, { form }),
          }),
        ],
      }),
      jsx(Show, {
        when: saved,
        children: () =>
          jsx('div', {
            'data-video-saved': '',
            class: 'msui-block',
            children: [
              jsx(Button, { size: 'sm', onClick: run(() => model.saveAgain()), children: 'Save again' }),
              jsx(Button, { size: 'sm', 'aria-label': 'Clear the file', onClick: () => model.clear(), children: '✕' }),
            ],
          }),
      }),
      jsx(ActionFooter, {
        label: 'Render',
        info: model.info,
        busy: derive(model.footer, (f) => f.kind === 'rendering'),
        disabled: derive(model.reason, (r) => r !== undefined),
        reason: model.reason,
        onApply: run(() => model.render()),
      }),
    ],
  });
}

/** The Animation side with the page's download. */
export const AnimationView = animationView();
