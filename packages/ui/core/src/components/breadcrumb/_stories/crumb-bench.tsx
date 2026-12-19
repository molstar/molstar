/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The breadcrumb's stories' bench (breadcrumb §1): a `PickPath`'s breadcrumb, widen and narrow commands of a real
// `CommandManager`.

import { derive, State } from '@molstar/core/reactive';
import { CommandManager } from '../../../commands/manager.js';
import { onCleanup } from '../../../dom/index.js';
import { PickPath, type PickStep } from '../../../selection/pick-path.js';
import { installTooltips } from '../../tooltip/tooltip.js';
import { Breadcrumb } from '../breadcrumb.js';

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
