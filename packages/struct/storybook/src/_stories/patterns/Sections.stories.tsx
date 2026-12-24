/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Pattern: Sections (README.md). A panel of tasks: `Expandable` wells in an `ExpandableList`, each its header (the
// title, terse muted meta, the chevron), its form, its one action in its well (`ActionFooter`).

import { derive } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { ActionFooter } from '@molstar/ui/components/action-footer/action-footer';
import { Expandable, ExpandableList } from '@molstar/ui/components/expandable/expandable';
import { ParamsForm } from '@molstar/ui/forms/params/params-form';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { ViewStack } from '@molstar/ui/components/view/blocks';
import { Docked, NarrowWidth, Page, pattern, View } from './support.js';

const meta: Meta = { title: 'Viewer/Design/Patterns/Sections', parameters: { layout: 'fullscreen' } };
export default meta;
type Story = StoryObj;

const rules = [
  'B7: a panel’s sections are wells (Expandable’s default): a quiet surface at the concentric radius, its header, body and footer inside it; no other box.',
  'styles §8.3: sections a unit apart (ExpandableList); an open section has a unit under its header and two at its bottom; only the outermost stack fills the body, so a fold keeps its place.',
  'styles §2: a section’s header is 12 strong (a step under the view’s 14 title).',
  'B3: folds are neutral: the title in the text color, the chevron on the trailing column; the meta muted and terse (“2 changed”), nothing when nothing changed.',
  'styles §8.3: a section’s action is in its well (ActionFooter): set defaults at its start, the action (the one accent) at its end, two units under the content.',
  'styles §5: nested groups indent a form level (12) and keep one value column for the whole form.',
  'B1: a strip of words gets no caption: its picked segment says the value, its section or row says what it chooses (Tracks | Text under Style).',
  'styles §5, when a strip fits: a choice of long names (Color, Transparency, Glow) is a select in the form, never a strip that wraps.',
  'styles §8.2: the well’s body pads as the view does: a form, a row or a .msui-block lands on the well’s text column (its title’s).',
];

const options = (list: string[]) => list.map((x): [string, string] => [x.toLowerCase(), x]);

const lightingParams = {
  preset: PD.Select('studio', options(['Studio', 'Flat', 'Soft', 'Dramatic'])),
  ambient: PD.Numeric(40, { min: 0, max: 100, step: 1 }),
  key: PD.Numeric(80, { min: 0, max: 100, step: 1 }),
  shadows: PD.Group(
    {
      on: PD.Boolean(true, { label: 'Cast shadows' }),
      softness: PD.Numeric(30, { min: 0, max: 100, step: 1 }),
      occlusion: PD.Group(
        {
          on: PD.Boolean(false, { label: 'Ambient occlusion' }),
          radius: PD.Numeric(5, { min: 1, max: 20, step: 0.5 }),
        },
        { label: 'Occlusion', isExpanded: true },
      ),
    },
    { label: 'Shadows', isExpanded: true },
  ),
};

const colorParams = {
  // what to change: a select, never a strip of long names (ui styles §5, when a strip fits)
  kind: PD.Select('color', options(['Color', 'Transparency', 'Glow']), { label: 'Kind' }),
  color: PD.Color(0xd95f02 as never),
  strength: PD.Numeric(100, { min: 0, max: 100, step: 1 }),
};

const cameraParams = {
  mode: PD.Select('perspective', options(['Perspective', 'Orthographic'])),
  fov: PD.Numeric(45, { min: 10, max: 120, step: 1 }, { label: 'Field of view' }),
};

const units = { ambient: '%', key: '%', softness: '%', radius: 'Å', strength: '%', fov: '°' };

/** "N changed" (B3), from the form's values against its defaults; nothing when none. */
function changed(form: ParamsFormModel<PD.Params>) {
  const defaults = PD.getDefaultValues(form.params);
  return derive(form.values, (v) => {
    const n = Object.keys(form.params).filter((k) => !PD.isParamEqual(form.params[k], v[k], defaults[k])).length;
    return n ? `${n} changed` : '';
  });
}

/** One task as a well: its form, its meta, its action in its footer. */
function Section(props: {
  title: string;
  form: ParamsFormModel<PD.Params>;
  open?: boolean;
  action?: string;
  lead?: () => unknown;
}) {
  const { form } = props;
  return (
    <Expandable
      title={props.title}
      open={!!props.open}
      trailing={changed(form)}
      footer={
        props.action
          ? () => <ActionFooter action={{ label: props.action!, run: () => {} }} onReset={() => form.reset()} />
          : undefined
      }
    >
      {() => (
        <ViewStack>
          {props.lead ? (props.lead() as never) : null}
          <ParamsForm form={form} units={units} />
        </ViewStack>
      )}
    </Expandable>
  );
}

function Sections(_props: { narrow?: boolean }) {
  const lighting = new ParamsFormModel(lightingParams as PD.Params, { ambient: 55, key: 70 });
  const color = new ParamsFormModel(colorParams as PD.Params);
  const camera = new ParamsFormModel(cameraParams as PD.Params);
  const clipping = new ParamsFormModel({ radius: PD.Numeric(12, { min: 1, max: 60, step: 1 }) } as PD.Params, {
    radius: 20,
  });
  return (
    <ExpandableList>
      <Section title="Lighting" form={lighting} open action="Apply" />
      <Section title="Color, transparency, glow" form={color} open action="Apply" />
      <Section title="Camera" form={camera} />
      <Section title="Clipping" form={clipping} action="Apply" />
    </ExpandableList>
  );
}

export const Wells: Story = {
  render: () =>
    pattern(() => (
      <Page rules={rules}>
        {() => (
          <>
            <Docked height={820}>
              <View title="Canvas" view={() => <Sections />} />
            </Docked>
            <Docked width={NarrowWidth} height={820}>
              <View title="Canvas" view={() => <Sections narrow />} />
            </Docked>
          </>
        )}
      </Page>
    )),
};
