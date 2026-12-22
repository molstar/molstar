/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Panel pattern (styles §8.4, shell §3.1): one docked view, a fill view holding two frames: the tree's (no header of
// its own: the view's names it), its toolbar over the tree, and the picked node's inspector under it at a fixed height,
// with its own header. Each frame pads once and scrolls to the view's edge, its scrollbar in the side padding.

import { derive, State } from '@molstar/core/reactive';
import { For } from '@molstar/ui/dom';
import { ViewEmpty } from '@molstar/ui/components/view/blocks';
import { HeaderEye, ReprInspector } from './inspector.js';
import { type PatternScene, SceneToolbar, SceneTree } from './scene.js';
import { DefaultWidth, Docked, View } from './support.js';

const kindOf = (id: string, scene: PatternScene) => {
  const n = scene.node(id);
  return n?.type
    ? 'Representation'
    : n?.lazy || n?.label === 'Components'
      ? 'Group'
      : n?.parent
        ? 'Component'
        : 'Structure';
};

/** The inspector under the tree: the picked node's, or what to do when nothing is picked. */
function Inspector(props: { scene: PatternScene; narrow: boolean }) {
  const { scene } = props;
  return (
    <For
      each={derive(scene.picked, (p) => (p ? [p] : []))}
      fallback={() => (
        <View title="Inspector" closable={false} view={() => <ViewEmpty>Pick a row to edit it here.</ViewEmpty>} />
      )}
    >
      {(id) => {
        const n = scene.node(id)!;
        // A representation is titled by the node it is for (B3): its component.
        const title = n.type ? (scene.node(n.parent ?? '')?.label ?? n.label) : n.label;
        const hidden = new State(scene.hidden.value.has(id));
        return (
          <View
            title={title}
            kind={kindOf(id, scene)}
            closable={false}
            actions={() => <HeaderEye name={title} hidden={hidden} />}
            view={() => <ReprInspector narrow={props.narrow} />}
          />
        );
      }}
    </For>
  );
}

/** The Scene panel: a docked view (its ✕), the tree's frame (toolbar, tree) over the inspector's. */
export function ScenePanel(props: {
  scene: PatternScene;
  width?: number;
  height?: number;
  inspectorHeight?: number;
  optionsOpen?: boolean;
  searching?: boolean;
  menuOpen?: boolean;
  /** The positioned place the command menu centres in (default: the panel). */
  stage?: () => HTMLElement | undefined;
}) {
  const width = props.width ?? DefaultWidth;
  let docked: HTMLElement | undefined;
  const panel = (
    <Docked width={width} height={props.height ?? 680}>
      <View
        title="Scene"
        fill
        view={() => (
          <>
            <div style="flex: 1; min-height: 0; display: flex; flex-direction: column;">
              <View
                title="Scene"
                head="none"
                closable={false}
                fill
                view={() => (
                  <>
                    <SceneToolbar
                      scene={props.scene}
                      stage={() => props.stage?.() ?? docked}
                      column={() => docked}
                      optionsOpen={props.optionsOpen}
                      searching={props.searching}
                      menuOpen={props.menuOpen}
                    />
                    <SceneTree scene={props.scene} />
                  </>
                )}
              />
            </div>
            <div
              style={`flex: none; height: ${props.inspectorHeight ?? 320}px; display: flex; flex-direction: column;`}
            >
              <Inspector scene={props.scene} narrow={width < 240} />
            </div>
          </>
        )}
      />
    </Docked>
  ) as HTMLElement;
  docked = panel;
  return panel;
}
