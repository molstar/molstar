/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene's lower half (viewer › Scene › Inspector): the picked row's, the state tree's cell's, or Animation's in its
// place; under the rows, or in an element of its own in a page (viewer › Hosts › Panels alone, Scene in two).

import { derive, listen } from '@molstar/core/reactive';
import { LazyPart } from '@molstar/ui/components/content/lazy-part';
import { activity, domView, onCleanup, Show } from '@molstar/ui/dom';
import type { PanelContext } from '../../panels/panel.js';
import { focusedIn } from '../../root.js';
import { AnimationCode } from '../animation/animation-tab.js';
import { StateTreeCode } from '../state-tree/state-tree-view.js';
import type { SceneAnimation } from './scene-animation.js';
import { type SceneContext, type SceneHost, SceneModels, sceneContext } from './scene-host.js';
import { Inspector } from './scene-inspector-view.js';

/** Scene's models: a page's are its `ui`'s, a viewer's this view's (two Scenes pick apart). */
export function sceneModels(host: SceneHost): SceneModels {
  if (host.apart) return host.shared.of('scene.models', () => new SceneModels(host));
  const models = new SceneModels(host);
  onCleanup(() => models.dispose());
  return models;
}

/** The inspector of what is picked. */
export const pickedHalf = (ctx: SceneContext, models: SceneModels) =>
  (<Inspector model={models.inspector} tree={models.tree} ctx={ctx} run={models.run} />) as HTMLElement;

/**
 * The lower half: `own` (the picked thing's part), or Animation in its place while that is on; `own` hidden, not taken
 * away, so what it showed is there again (viewer › Animation).
 */
export function lowerHalf(ctx: SceneContext, own: () => HTMLElement): HTMLElement {
  const { animation } = ctx.viewer;
  return (
    <div style="display: contents;">
      <div style={derive(animation.on, (on) => (on ? 'display: none;' : 'display: contents;'))}>
        {activity(
          derive(animation.on, (on) => !on),
          own,
        )}
      </div>
      <Show when={animation.on}>
        {() => (
          <LazyPart code={AnimationCode} what="The Animation panel">
            {(m) => (
              <m.AnimationPart
                model={animation.model(() => new m.AnimationModel(ctx.plugin))}
                onClose={() => animation.hide()}
              />
            )}
          </LazyPart>
        )}
      </Show>
    </div>
  ) as HTMLElement;
}

/** Animation's Escape in `element`, and the focus it had back to its button, wherever that is. */
export function closesAnimation(element: HTMLElement, animation: SceneAnimation, models: SceneModels): void {
  // before a tree's own (unpick): a listener on the element itself hears it before the trees' `onKeyDown`s, which are
  // delegated; a field and what opens over the panel keep theirs
  element.addEventListener('keydown', (e) => {
    if (e.key !== 'Escape' || e.defaultPrevented || !animation.on.value) return;
    if ((e.target as HTMLElement).matches('input, textarea, select')) return;
    e.preventDefault();
    e.stopPropagation();
    animation.hide();
  });
  onCleanup(
    listen(animation.on, () => {
      // before it goes (`flush`)
      if (animation.on.value || !focusedIn(element)?.closest('[data-scene-animation]')) return;
      models.rows?.querySelector<HTMLElement>('[data-animation-toggle]')?.focus();
    }),
  );
}

/** The lower half in an element of its own (a page's `core.scene.inspector`). */
export const SceneInspectorView = domView<PanelContext>(({ ctx: given }) => {
  const ctx = sceneContext(given);
  const models = sceneModels(ctx.viewer);
  const { stateTree, animation } = ctx.viewer;
  // the cell once the tree is drawn; until then, and with no Scene mounted, what is picked
  const cell = derive([stateTree.on, stateTree.page], (on, page) => (on ? page : undefined));
  const own = () =>
    (
      <div style="display: contents;">
        <div style={derive(cell, (c) => (c ? 'display: none;' : 'display: contents;'))}>
          {activity(
            derive(cell, (c) => !c),
            () => pickedHalf(ctx, models),
          )}
        </div>
        <Show when={cell}>
          {(page) => (
            <LazyPart code={StateTreeCode} what="The State tree">
              {(m) => <m.StateTreeCell model={page} />}
            </LazyPart>
          )}
        </Show>
      </div>
    ) as HTMLElement;
  const element = (
    <div
      style="display: flex; flex-direction: column; flex: 1 1 auto; min-height: 0;"
      data-scene-panel=""
      data-scene-half=""
      data-panel-fit=""
    >
      {lowerHalf(ctx, own)}
    </div>
  ) as HTMLElement;
  closesAnimation(element, animation, models);
  models.half = element;
  onCleanup(() => {
    if (models.half === element) models.half = undefined;
  });
  return element;
});
