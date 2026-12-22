/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Pattern: Popover from a button (README.md). From a view's header action it covers the panel's column; from a button
// with no panel it is as wide as its content (at most 340 px), its end on the button's.

import { derive, State } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Button } from '@molstar/ui/components/button/button';
import { Icon } from '@molstar/ui/components/icon/icon';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { Popover } from '@molstar/ui/components/popover/popover';
import { Show } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { ViewRow } from '@molstar/ui/components/view/row';
import { optionsParams, optionsUnits } from './commands.js';
import { Docked, Page, Place, pattern, View } from './support.js';

const meta: Meta = { title: 'Viewer/Design/Patterns/Popover', parameters: { layout: 'fullscreen' } };
export default meta;
type Story = StoryObj;

const rules = [
  'styles §6: a popover covers its column: opened from a panel it takes the panel’s left edge and width, never wider; with no panel it is as wide as its content, at most 340 px, its end on the button’s.',
  'styles §8.2: a slot that takes another’s content pads as the view does: over a panel its title and its form’s labels land on the view’s text column, its fields end on the trailing column.',
  'styles §6, B7: only what floats is raised and shadowed: the popover (lg radius, the overlay shadow); the panel stays flat.',
  'styles §7.1: it rises from its anchor at the enter duration and leaves at once (Escape, a press outside); the focus goes to its first control and back to the button.',
  'styles §8.4: a view’s own actions are ghost sm icon buttons in its header; the one with a popover is pressed while it is open.',
];

/** A popover's state, opened once its button is placed (a story's opened state). */
function opened(button: () => HTMLElement | undefined) {
  const anchor = new State<HTMLElement | undefined>(undefined);
  setTimeout(() => anchor.set(button()), 50);
  return anchor;
}

/** From a view's header action: it covers the panel. */
function FromHeader() {
  let docked: HTMLElement | undefined;
  let gear: HTMLElement | undefined;
  const anchor = opened(() => gear);
  const form = new ParamsFormModel(optionsParams);
  const el = (
    <Docked height={360}>
      <View
        title="Scene"
        actions={() => (
          <span
            style="display: contents;"
            ref={(e: HTMLElement) => queueMicrotask(() => (gear = e.querySelector('button') ?? undefined))}
          >
            <Button
              variant="ghost"
              size="sm"
              title="Options"
              pressed={derive(anchor, (a) => !!a)}
              icon={<Icon name="settings" />}
              onClick={(e) => anchor.set(anchor.value ? undefined : (e.currentTarget as HTMLElement))}
            />
          </span>
        )}
        view={() => (
          <>
            <ViewRow icon="structure" label="1CBS" description="3,624 atoms" />
            <ViewRow icon="structure" label="4HHB" description="4,779 atoms" />
            <Show when={anchor}>
              {(a) => (
                <Popover anchor={a} column={docked ?? null} title="Options" onClose={() => anchor.set(undefined)}>
                  <ParamsForm form={form} units={optionsUnits} />
                </Popover>
              )}
            </Show>
          </>
        )}
      />
    </Docked>
  ) as HTMLElement;
  docked = el;
  return el;
}

/** From a button with no panel (on the stage): as wide as its content, its end on the button's end. */
function FromStage() {
  let button: HTMLElement | undefined;
  const anchor = opened(() => button);
  const form = new ParamsFormModel(optionsParams);
  return (
    <div style="position: relative; width: 420px; height: 360px; background: var(--msui-surface-sunken); box-shadow: inset 0 0 0 1px var(--msui-line);">
      <div
        style="position: absolute; right: var(--msui-space-3); top: var(--msui-space-3);"
        ref={(e: HTMLElement) => queueMicrotask(() => (button = e.querySelector('button') ?? undefined))}
      >
        <Button
          icon={<Icon name="sun" />}
          onClick={(e) => anchor.set(anchor.value ? undefined : (e.currentTarget as HTMLElement))}
        >
          Lighting
        </Button>
      </div>
      <Show when={anchor}>
        {(a) => (
          <Popover anchor={a} column={null} title="Lighting" onClose={() => anchor.set(undefined)}>
            <ParamsForm form={form} units={optionsUnits} />
          </Popover>
        )}
      </Show>
    </div>
  );
}

export const FromAButton: Story = {
  name: 'From a button',
  render: () =>
    pattern(() => (
      <Page rules={rules}>
        {() => (
          <>
            <Place label="From a view’s header: covers the panel">
              <FromHeader />
            </Place>
            <Place label="From a button on the stage: as wide as its content">
              <FromStage />
            </Place>
          </>
        )}
      </Page>
    )),
};
