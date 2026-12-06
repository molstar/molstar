/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Note, page, story, ThemePair } from '../../../_stories/support.js';
import { CommandManager } from '../../../commands/manager.js';
import { onCleanup } from '../../../dom/index.js';
import { PickPath, type PickStep } from '../../../selection/pick-path.js';
import { installTooltips } from '../../tooltip/tooltip.js';
import { Breadcrumb } from '../breadcrumb.js';

/**
 * The breadcrumb (breadcrumb §1) of a `PickPath`: the path up to the step it is at, the last the current one. Widen and
 * narrow are commands of a real `CommandManager`, their keys through its keymap (`handleKey`): ⌥↑ widen, ⌥↓ narrow.
 * Drag the width: the line is cut from the middle behind an ellipsis whose menu lists what it hides.
 */
const meta: Meta = { title: 'Components/Breadcrumb' };
export default meta;

type Level = 'root' | 'folder' | 'subfolder' | 'file' | 'section' | 'line';
const Levels: readonly Level[] = ['root', 'folder', 'subfolder', 'file', 'section', 'line'];
const Steps: readonly PickStep<Level>[] = [
  { level: 'root', id: 'root', label: 'Workspace' },
  { level: 'folder', id: 'source', label: 'source' },
  { level: 'subfolder', id: 'render', label: 'rendering pipeline' },
  { level: 'file', id: 'file', label: 'material-shaders.ts' },
  { level: 'section', id: 'section', label: 'function compileShader' },
  { level: 'line', id: 'line', label: 'line 214' },
];

/** The bench of the stories (and their test): a width, the breadcrumb, a log. */
export function CrumbBench(props: { width: number }) {
  const path = new PickPath<Level>({ levels: Levels });
  path.pick(Steps);
  const width = new State(props.width);
  const log = new State('');
  const manager = new CommandManager<object>({
    context: new State<object>({}).asReadonly,
    formats: { get: () => undefined },
  });
  manager.register([
    {
      id: 'pick.widen',
      title: 'Widen the pick',
      category: 'Pick',
      shortcut: { key: 'ArrowUp', alt: true },
      when: () => (path.canWiden() ? true : 'At the root'),
      run: () => {
        path.widen();
        return {};
      },
    },
    {
      id: 'pick.narrow',
      title: 'Narrow the pick',
      category: 'Pick',
      shortcut: { key: 'ArrowDown', alt: true },
      when: () => (path.canNarrow() ? true : 'At the deepest step'),
      run: () => {
        path.narrow();
        return {};
      },
    },
  ]);
  const steps = derive(path.value, (v) => v.steps.slice(0, v.at + 1));
  return (
    <div
      tabIndex={0}
      style="display: grid; gap: var(--msui-space-2); outline: none;"
      ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      onKeyDown={(e) => {
        if (manager.handleKey(e)) e.preventDefault();
      }}
    >
      <input
        type="range"
        min="120"
        max="560"
        value={String(props.width)}
        aria-label="Width"
        onInput={(e) => width.set(Number(e.currentTarget.value))}
      />
      <div style={derive(width, (w) => `width: ${w}px; border: 1px dashed var(--msui-line);`)}>
        <Breadcrumb
          steps={steps}
          go={(s) => {
            path.pick(path.value.value.steps, { at: path.value.value.steps.indexOf(s as PickStep<Level>) });
            log.set(`Go: ${s.label}`);
          }}
        />
      </div>
      <p style="margin: 0; min-height: 1lh; color: var(--msui-text-muted);">{log}</p>
    </div>
  );
}

/** The whole path where it fits: buttons a row high, a chevron between, the last the current page. */
export const Default: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <Note>Focus a side: ⌥↑ widens, ⌥↓ narrows. A step goes there; its whole label on hover.</Note>
        <ThemePair children={() => <CrumbBench width={560} />} />
      </div>
    )),
};

/** Too narrow: cut from the middle, the first and the last kept; the ellipsis's menu lists the hidden steps. */
export const Cut: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <ThemePair children={() => <CrumbBench width={260} />} />
      </div>
    )),
};
