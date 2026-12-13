/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Pattern: Inspector (README.md). Identity, the quick section, the full form, a section with its action; and a level.

import { State } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { HeaderEye, LevelInspector, ReprInspector } from './inspector.js';
import { Docked, NarrowWidth, Page, pattern, View } from './support.js';

const meta: Meta = { title: 'Viewer/Design/Patterns/Inspector', parameters: { layout: 'fullscreen' } };
export default meta;
type Story = StoryObj;

const rules = [
  'B3: the title names the node (Polymer), its kind muted after it (Representation), the eye the header’s action; nothing above the identity.',
  'styles §8.5: the facts line is a plain row (no slot): its label then its muted facts, on the text column.',
  'styles §5 (captions), B1: a strip of shortcuts sits under a caption naming its value (Type Cartoon, Color Chain ID); its icons and tiles carry no label of their own.',
  'B3: the quick section holds only the few custom controls used most (type, color, opacity; a volume’s level and slice plane); every other param is the form’s, below.',
  'styles §4.1: the type strip is Segmented lg (32 px segments, 20 px icons), md at the narrowest width.',
  'styles §6 (picked tiles): swatches 32 × 24 in the controls’ shape, the picked one ringed concentrically, two units apart.',
  'styles §6: the Uniform tile is painted with its color; a press picks it and opens ColorPicker in a Popover over the panel’s column, Escape back to the tile; nothing above moves.',
  'styles §8.2: every block without a label of its own (a strip, a caption, the plot) takes .msui-block: on the text column.',
  'B3: the full form: a select per choice (Type, Color theme, Size theme) with its params button opening that choice’s params in place.',
  'styles §5: one label column for the whole form; a group (Visuals) indents a form level and keeps the value column; a number’s unit after it (Å, %).',
  'styles §8.3: a section’s action is in its well (ActionFooter): Set defaults at its start, Apply (the one accent) at its end, on the trailing column.',
  'B3: a fold’s meta is muted and terse: “1 changed”, nothing when none.',
  'styles §8.5, B5: a level’s color is a ColorTile in its row’s slot; a press opens ColorPicker in a Popover covering the panel’s column (styles §6).',
  'B2: blocks two units apart (ViewStack), rows 24, controls 20; nothing touches.',
];

export const Representation: Story = {
  render: () =>
    pattern(() => (
      <Page rules={rules}>
        {() => {
          let wide: HTMLElement | undefined;
          let narrow: HTMLElement | undefined;
          wide = (
            <Docked height={860}>
              <View
                title="Polymer"
                kind="Representation"
                actions={() => <HeaderEye name="Polymer" hidden={new State(false)} />}
                view={() => <ReprInspector clipOpen column={() => wide} />}
              />
            </Docked>
          ) as HTMLElement;
          narrow = (
            <Docked width={NarrowWidth} height={860}>
              <View
                title="Polymer"
                kind="Representation"
                actions={() => <HeaderEye name="Polymer" hidden={new State(true)} />}
                view={() => <ReprInspector narrow column={() => narrow} />}
              />
            </Docked>
          ) as HTMLElement;
          return (
            <>
              {wide}
              {narrow}
            </>
          );
        }}
      </Page>
    )),
};

export const Level: Story = {
  name: 'A level',
  render: () =>
    pattern(() => (
      <Page rules={rules}>
        {() => {
          let docked: HTMLElement | undefined;
          const panel = (
            <Docked height={560}>
              <View
                title="Isosurface"
                kind="Volume representation"
                actions={() => <HeaderEye name="Isosurface" hidden={new State(false)} />}
                view={() => <LevelInspector column={() => docked} />}
              />
            </Docked>
          ) as HTMLElement;
          docked = panel;
          let docked2: HTMLElement | undefined;
          const opened = (
            <Docked height={560}>
              <View
                title="Isosurface"
                kind="Volume representation"
                actions={() => <HeaderEye name="Isosurface" hidden={new State(false)} />}
                view={() => <LevelInspector column={() => docked2} pickerOpen />}
              />
            </Docked>
          ) as HTMLElement;
          docked2 = opened;
          return (
            <>
              {panel}
              {opened}
            </>
          );
        }}
      </Page>
    )),
};
