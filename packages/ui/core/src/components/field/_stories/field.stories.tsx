/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { story } from '../../../_stories/support.js';
import { type Child, onCleanup } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { ColorPicker } from '../../color/color-picker.js';
import { Swatches } from '../../swatches/swatches.js';
import { installTooltips } from '../../tooltip/tooltip.js';
import { ChoiceRow } from '../choice-row.js';
import { FactList, FactRow } from '../fact-row.js';
import type { FieldGesture } from '../field-binding.js';
import { Interval } from '../interval.js';
import { NumberField } from '../number-field.js';
import { FormGroup, Row } from '../row.js';
import { Slider } from '../slider.js';

const meta: Meta = { title: 'Components/Fields' };
export default meta;

const panel = (content: () => Child) =>
  story(() => (
    <div
      ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      class="msui-surface"
      style="width: 320px; margin: var(--msui-space-4);"
    >
      {content()}
    </div>
  ));

/** What a host's transaction does: the value before kept at the press, a step at the release, put back at a cancel. */
function host<T>(value: { value: T; set(v: T): void }, steps: { value: number; set(n: number): void }): FieldGesture {
  let before = value.value;
  return {
    begin: () => {
      before = value.value;
    },
    commit: () => {
      if (!Object.is(before, value.value)) steps.set(steps.value + 1);
    },
    cancel: () => value.set(before),
  };
}

/**
 * One edit for every field: a drag is one step, a held arrow one, a typed number one. Escape while the button is held
 * puts the value back.
 */
export const OneDragOneStep: StoryObj = {
  render: () =>
    panel(() => {
      const steps = state(0);
      const size = state(1.4);
      const range = state<[number, number]>([2, 6]);
      const color = state(0x0090ff);
      return (
        <FormGroup>
          <Row head="Size">
            <Slider
              aria-label="Size"
              value={size}
              min={0}
              max={5}
              step={0.1}
              unit="Å"
              gesture={host(size, steps)}
              onChange={(v) => size.set(v)}
            />
          </Row>
          <Row head="Between">
            <Interval
              value={range}
              min={0}
              max={10}
              step={0.5}
              unit="Å"
              ends={['Between, from', 'Between, to']}
              gesture={host(range, steps)}
              onChange={(v) => range.set(v)}
            />
          </Row>
          <Row head="Color">
            <ColorPicker value={color} gesture={host(color, steps)} onChange={(c) => color.set(c)} />
          </Row>
          <FactList>
            <FactRow label="Undo steps" value={derive(steps, String)} />
          </FactList>
        </FormGroup>
      );
    }),
};

/** Several objects picked, their values not the same: none is shown, and the first change is for all of them. */
export const SeveralValues: StoryObj = {
  render: () =>
    panel(() => {
      const several = { size: state(true), range: state(true), count: state(true), color: state(true) };
      const size = state(1.4);
      const range = state<[number, number]>([2, 6]);
      const count = state(3);
      const color = state<string>('chain');
      const set =
        <T,>(name: keyof typeof several, to: { set(v: T): void }) =>
        (v: T) => {
          to.set(v);
          several[name].set(false);
        };
      return (
        <FormGroup>
          <Row head="Size">
            <Slider
              aria-label="Size"
              value={size}
              several={several.size}
              min={0}
              max={5}
              step={0.1}
              unit="Å"
              onChange={set('size', size)}
            />
          </Row>
          <Row head="Between">
            <Interval
              value={range}
              several={several.range}
              min={0}
              max={10}
              ends={['Between, from', 'Between, to']}
              onChange={set('range', range)}
            />
          </Row>
          <Row head="Copies">
            <NumberField aria-label="Copies" value={count} several={several.count} onChange={set('count', count)} />
          </Row>
          <Row head="Color">
            <Swatches
              label="Color"
              several={several.color}
              options={[
                { value: 'chain', label: 'Chain', colors: ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728'] },
                { value: 'element', label: 'Element', colors: ['#909090', '#3050f8', '#ff0d0d', '#ffff30'] },
              ]}
              value={color}
              onChange={set('color', color)}
            />
          </Row>
        </FormGroup>
      );
    }),
};

/** An app's own rows: a choice, a row whose note comes and goes, and facts, on one set of columns. */
export const Rows: StoryObj = {
  render: () =>
    panel(() => {
      const method = state('fit');
      const copies = state(3);
      return (
        <>
          <FormGroup>
            <ChoiceRow
              label="Method"
              options={[
                ['fit', 'Fit'],
                ['match', 'Match'],
                ['both', 'Both'],
              ]}
              value={method}
              unavailable={{ both: 'Needs two structures' }}
              onChange={(v) => method.set(v)}
            />
            <Row head="Copies" note={derive(copies, (n) => (n > 10 ? 'Many copies draw slowly' : undefined))}>
              <NumberField aria-label="Copies" value={copies} onChange={(n) => copies.set(n)} />
            </Row>
          </FormGroup>
          <FactList>
            <FactRow label="Atoms" value="58,870" />
            <FactRow label="Title" value="Crystal structure of a very long name that is cut to its line" />
          </FactList>
        </>
      );
    }),
};
