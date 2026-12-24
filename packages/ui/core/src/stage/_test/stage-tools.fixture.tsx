/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page `stage-tools.browser.ts` builds and loads in Chromium (by hand, `test:browser`): a stage whose canvas hears
// its input as a Mol* canvas does (core's `InputObserver`, what its camera turns by), and the story's drawing.

import '../../styles/base.js';
import { State } from '@molstar/core/reactive';
import { InputObserver } from '@molstar/core/util/input/input-observer';
import { render } from '../../dom/index.js';
import { adoptStyles } from '../../styles/registry.js';
import { LassoDemo } from '../_stories/lasso.js';
import { LineToolsDemo } from '../_stories/line-tools.js';
import { Stage } from '../stage.js';
import { StageModel } from '../stage-model.js';
import { type StagePressTool, stageTools } from '../stage-tools.js';

adoptStyles(document);
const container = document.createElement('div');
container.className = 'msui-root';
document.body.append(container);

const told: string[] = [];
const draw: StagePressTool = {
  id: 'draw',
  keyboard: 'None',
  down: () => ({
    move: () => told.push('move'),
    up: (_, click) => told.push(click ? 'click' : 'up'),
    cancel: () => told.push('cancel'),
  }),
};
const tool = new State<StagePressTool | undefined>(draw);
const model = new StageModel({ empty: false });
const canvas = document.createElement('canvas');
canvas.style.cssText = 'width: 100%; height: 100%; display: block;';
render(
  () => (
    <>
      <div id="camera" style="width: 600px; height: 300px; display: flex;">
        <Stage model={model} canvas={canvas} canvasLabel="Scene" tools={stageTools({ tool })} />
      </div>
      <div id="drawing">
        <LineToolsDemo tool="draw" />
      </div>
      <div id="lasso" style="position: absolute; inset: 0; background: white; visibility: hidden;">
        <LassoDemo />
      </div>
    </>
  ),
  container,
);

// what a camera follows: a drag, a pinch, a wheel, a click
const heard: string[] = [];
const input = InputObserver.fromElement(canvas);
input.drag.subscribe(() => void heard.push('drag'));
input.pinch.subscribe(() => void heard.push('pinch'));
input.wheel.subscribe(() => void heard.push('wheel'));
input.click.subscribe(() => void heard.push('click'));
input.interactionEnd.subscribe(() => void heard.push('end'));

const stageToolsPage = {
  setTool: (on: boolean) => tool.set(on ? draw : undefined),
  /**
   * What each side heard since the last call, in order, a repeat in a row once (a drag's moves are many, their count
   * the pointer's): a word heard again after another stays.
   */
  heard(): { canvas: string[]; tool: string[] } {
    const runs = (all: string[]) => all.filter((w, i) => w !== all[i - 1]);
    const r = { canvas: runs(heard), tool: runs(told) };
    heard.length = told.length = 0;
    return r;
  },
};
export type StageToolsPage = typeof stageToolsPage;
(window as unknown as { stageTools: StageToolsPage }).stageTools = stageToolsPage;
