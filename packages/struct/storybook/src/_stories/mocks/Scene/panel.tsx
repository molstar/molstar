/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { FakeStructPlugin } from '../../support/fake-plugin.js';
import { MockFrame } from '../../support/mock-frame.js';
import { SceneCtx, type SceneMockOptions, scenePlugin } from './context.js';
import { Frame, Inspector } from './inspector.js';
import { SceneToolbar } from './toolbar.js';
import { SceneTree } from './tree.js';
import { Docked } from '../../support/docked.js';

/** The Scene view: a view frame with a search and the tree, then the inspector of the picked row at a fixed height. */
export function ScenePanel(props: { ctx: SceneCtx; width: number; inspectorHeight?: number }) {
  const { ctx } = props;
  return (
    <Docked width={props.width} data={{ 'scene-panel': '' }}>
      <Frame
        title="Scene"
        fill
        closable
        view={() => (
          <>
            <div style="flex: 1; min-height: 0; display: flex; flex-direction: column;">
              <Frame
                title="Scene"
                head="none"
                fill
                view={() => (
                  <>
                    <SceneToolbar ctx={ctx} />
                    <SceneTree ctx={ctx} />
                  </>
                )}
              />
            </div>
            <Inspector ctx={ctx} height={props.inspectorHeight} narrow={props.width < 330} />
          </>
        )}
      />
    </Docked>
  );
}

/** What the canvas side shows: a stand-in, so the panel sits where it does in the viewer. */
function Stage() {
  return (
    <div style="flex: 1; min-width: 0; display: grid; place-items: center; color: var(--msui-text-muted); background: var(--msui-bg);">
      <span>canvas</span>
    </div>
  );
}

/** A story's whole mock: the panel beside a stage stand-in, the commands strip and the notes under it. */
export function SceneMock(props: SceneMockOptions & { notes: readonly string[]; width?: number; height?: string }) {
  const plugin: FakeStructPlugin = scenePlugin(props.scene);
  const ctx = new SceneCtx(plugin, props);
  if (props.picked) plugin.commands.run('scene.inspect', { node: props.picked });
  return (
    <MockFrame plugin={plugin} notes={props.notes} height={props.height ?? '760px'}>
      <Stage />
      <ScenePanel ctx={ctx} width={props.width ?? 340} />
    </MockFrame>
  );
}
