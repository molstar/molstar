/** @jsxImportSource @molstar/ui/dom */
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Export › Animation's view (the package's `_spec`, Viewer part; viewer › Export, Outputs): below the shared frame the
// Image section draws, the animation's form and the footer (the output line, Render greyed with its reason, Saved with
// Save again and ✕). A chunk loaded with the plugin part the first time the Animation side is shown.

import { derive, State } from '@molstar/core/reactive';
import type { StructViewContext } from '@molstar/struct-viewer';
import { browserPorts } from '@molstar/struct-viewer/views/export/browser-ports';
import { ActionFooter } from '@molstar/ui/components/action-footer/action-footer';
import { Button } from '@molstar/ui/components/button/button';
import { FormGroup, ParamsForm } from '@molstar/ui/components/params/params-form';
import { domView, onCleanup, Show } from '@molstar/ui/dom';
import { ViewEmpty, ViewStack } from '@molstar/ui/shell/view-frame';
import { AnimationModel, type AnimationPorts } from './animation-model.js';
import { VideoExportId } from './types.js';

/** The Animation side for `ctx` with `ports` (a test's; the page's download by default). */
export function animationView(ports?: AnimationPorts) {
  return domView<StructViewContext>(({ ctx }) => {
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
    return (
      <ViewStack>
        <Show when={failed}>{(m) => <ViewEmpty>{`Video export could not load: ${m}`}</ViewEmpty>}</Show>
        <Show when={model}>{(m) => <AnimationBody model={m} say={say} />}</Show>
      </ViewStack>
    );
  });
}

function AnimationBody(props: { model: AnimationModel; say: (t: string) => void }) {
  const { model, say } = props;
  const run = (f: () => Promise<string>) => () => void f().then(say, (e: unknown) => say(String(e)));
  const saved = derive(model.footer, (f) => (f.kind === 'saved' ? f.result : undefined));
  return (
    <ViewStack>
      <FormGroup>
        <ParamsForm form={model.form} />
      </FormGroup>
      <Show when={model.otherForm}>
        {(form) => (
          <FormGroup>
            <ParamsForm form={form} />
          </FormGroup>
        )}
      </Show>
      <Show when={saved}>
        {() => (
          <div data-video-saved="" class="msui-block">
            <Button size="sm" onClick={run(() => model.saveAgain())}>
              Save again
            </Button>
            <Button size="sm" aria-label="Clear the file" onClick={() => model.clear()}>
              ✕
            </Button>
          </div>
        )}
      </Show>
      <ActionFooter
        label="Render"
        info={model.info}
        busy={derive(model.footer, (f) => f.kind === 'rendering')}
        disabled={derive(model.reason, (r) => r !== undefined)}
        reason={model.reason}
        onApply={run(() => model.render())}
      />
    </ViewStack>
  );
}

/** The Animation side with the page's download. */
export const AnimationView = animationView();
