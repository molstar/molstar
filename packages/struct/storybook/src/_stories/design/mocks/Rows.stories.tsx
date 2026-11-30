/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Mock: the row pattern and the concise expander. A row with its eye, an options toggle (pressed while open) and ⋯, its
// options unfolded under it (an indent on the row's icon, or a well); a sub-panel's fold as the concise expander (its
// label and a chevron beside it, the child inset), beside today's full-width fold. Shown in Measure's measurements and
// Clipping's cuts.

import { State } from '@molstar/core/reactive';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Button } from '@molstar/ui/components/button/button';
import { Expandable, ExpandableList } from '@molstar/ui/components/expandable/expandable';
import type { IconName } from '@molstar/ui/components/icon/icon';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { type Child, Show } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { SwitchRow, ViewHeading, ViewRow, ViewStack } from '@molstar/ui/shell/view-frame';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { ActionBar, ConciseFold, Docked, MockPage, mocks, openRowMenu, Place, RowOptions, View } from './support.js';

const meta: Meta = { title: 'Viewer/Design/Mocks/Rows and folds', parameters: { layout: 'fullscreen' } };
export default meta;
type Story = StoryObj;

const decides = [
  'one row pattern for a thing with options: icon, name, muted facts, then on the trailing column the options toggle, the eye, ⋯ (the eye last but one: the toggle sits where hover-only actions sit).',
  'the options toggle (sliders icon) opens the row’s own options under it in one press, pressed while open and always shown while open (it says the row’s state); the ⋯ menu keeps Hide, Focus, Select its points, Remove (no Options item).',
  'unfolded options are grouped under their row: recommended the indent (a guide from the row’s icon, the form one level in); the well is the alternative shown.',
  'a sub-panel’s fold is the concise expander: its label muted, a chevron right after it, a muted meta after that (what differs: “nothing”, “2 changed”); never the accent, never full width with the chevron at the far end.',
  'an unfolded child is inset one form level (12) from the fold’s label; its own rows and forms keep their columns inside.',
  'an action inside options (Cut away the outside instead) is a button on the text column, inside the padding.',
];

const questions = [
  'the indent (recommended) or the well for a row’s options?',
  'the concise expander as a @molstar/ui part (an `Expandable` variant `concise`, the params form’s group fold shared), or each view drawing the params form’s fold?',
];

const measureOptions = {
  label: PD.Text('', { label: 'Label' }),
  unit: PD.Text('Å'),
  textColor: PD.Color(Color(0x000000), { label: 'Text color' }),
  textSize: PD.Numeric(4.3, { min: 0.5, max: 10, step: 0.1 }, { label: 'Text size' }),
  lineColor: PD.Color(Color(0x90ee90), { label: 'Line color' }),
  lineWidth: PD.Numeric(0.04, { min: 0.01, max: 0.5, step: 0.01 }, { label: 'Line width' }),
};

const everyOptions = {
  textSize: PD.Numeric(4.3, { min: 0.5, max: 10, step: 0.1 }, { label: 'Text size' }),
  lineColor: PD.Color(Color(0x90ee90), { label: 'Line color' }),
  dashed: PD.Boolean(true, { label: 'Dashed lines' }),
};

const cutOptions = {
  depth: PD.Numeric(12, { min: 1, max: 60, step: 0.5 }, { label: 'Depth' }),
  representations: PD.Select(
    'all',
    [
      ['all', 'All representations'],
      ['some', 'Cartoon, Ball & Stick'],
    ],
    { label: 'Representations' },
  ),
};

const positionOptions = {
  x: PD.Numeric(-19.1, { min: -100, max: 100, step: 0.1 }, { label: 'Center x' }),
  width: PD.Numeric(24, { min: 1, max: 100, step: 0.5 }, { label: 'Width' }),
  height: PD.Numeric(18, { min: 1, max: 100, step: 0.5 }, { label: 'Height' }),
};

const clipSettings = {
  ghost: PD.Boolean(true, { label: 'Ghost of what is cut' }),
  opacity: PD.Numeric(20, { min: 0, max: 100, step: 1 }, { label: 'Ghost opacity' }),
};

const units = {
  opacity: '%',
  textSize: 'Å',
  lineWidth: 'Å',
  depth: 'Å',
  x: 'Å',
  width: 'Å',
  height: 'Å',
};

const form = (params: PD.Params) => <ParamsForm form={new ParamsFormModel(params)} units={units} />;

/** A row with its eye, its options toggle and ⋯, its options unfolded under it while the toggle is pressed. */
function OptionsRow(props: {
  icon: IconName;
  label: string;
  facts: string;
  open?: boolean;
  hidden?: boolean;
  kind: 'indent' | 'well';
  options: () => Child;
}) {
  const open = new State(!!props.open);
  const hidden = new State(!!props.hidden);
  return (
    <>
      <ViewRow
        icon={props.icon}
        label={props.label}
        description={props.facts}
        trailing={
          <>
            <Button
              variant="ghost"
              size="xs"
              icon="sliders-horizontal"
              title="Options"
              pressed={open}
              rowState={open}
              aria-expanded={open}
              onClick={() => open.set(!open.value)}
            />
            <Button
              variant="ghost"
              size="xs"
              icon={hidden.value ? 'eye-off' : 'eye'}
              title={hidden.value ? 'Show' : 'Hide'}
              rowState={hidden}
              onClick={() => hidden.set(!hidden.value)}
            />
            <Button
              variant="ghost"
              size="xs"
              icon="ellipsis"
              title="More"
              onClick={(e) =>
                openRowMenu(e.currentTarget as HTMLElement, [
                  { id: 'hide', label: 'Hide', icon: 'eye-off', run: () => {} },
                  { id: 'focus', label: 'Focus', icon: 'focus', run: () => {} },
                  { id: 'select', label: 'Select its points', icon: 'mouse-pointer-click', run: () => {} },
                  { id: 'remove', label: 'Remove', icon: 'trash-2', separated: true, run: () => {} },
                ])
              }
            />
          </>
        }
      />
      <Show when={open}>{() => <RowOptions kind={props.kind}>{props.options()}</RowOptions>}</Show>
    </>
  );
}

function MeasureBody(props: { kind: 'indent' | 'well'; long?: boolean }) {
  return (
    <ViewStack>
      <ViewHeading>Added</ViewHeading>
      <div class="msui-list">
        <OptionsRow
          icon="measure-distance"
          label="Distance 15.97 Å"
          facts={
            props.long ? 'SER 290 [auth 311] · A · 1TQN – PHE 281 [auth 302] · A · 1TQN' : 'SER 290 · A – PHE 281 · A'
          }
          open
          kind={props.kind}
          options={() => form(measureOptions)}
        />
        <OptionsRow
          icon="measure-angle"
          label="Angle 112.4°"
          facts="3 points"
          hidden
          kind={props.kind}
          options={() => form(measureOptions)}
        />
      </div>
      <ConciseFold title="Options for every measurement" meta="1 changed">
        {() => form(everyOptions)}
      </ConciseFold>
    </ViewStack>
  );
}

function ClippingBody(props: { kind: 'indent' | 'well' }) {
  return (
    <ViewStack>
      <ViewHeading>Cuts</ViewHeading>
      <div class="msui-list">
        <OptionsRow
          icon="box"
          label="Box 1"
          facts="4 representations"
          open
          kind={props.kind}
          options={() => (
            <>
              <ActionBar
                label="Cut"
                actions={[
                  {
                    id: 'flip',
                    label: 'Cut away the outside',
                    tip: 'Keep what is inside the cut instead',
                    icon: 'flip-vertical-2',
                  },
                ]}
              />
              {form(cutOptions)}
              <ConciseFold title="Kept whole" meta="nothing">
                {() => (
                  <div class="msui-list">
                    <SwitchRow label="Keep the selection whole" on={new State(false)} onChange={() => {}} />
                  </div>
                )}
              </ConciseFold>
              <ConciseFold title="Position and size" meta="2 changed" open>
                {() => form(positionOptions)}
              </ConciseFold>
              <ConciseFold title="Settings">{() => form(clipSettings)}</ConciseFold>
            </>
          )}
        />
        <OptionsRow icon="circle" label="Sphere 2" facts="All representations" kind={props.kind} options={() => null} />
      </div>
    </ViewStack>
  );
}

/** Today (for compare): the full-width flat fold in the accent, its child flush with the card. */
function Today() {
  return (
    <ViewStack>
      <ViewHeading>Added</ViewHeading>
      <div class="msui-list">
        <ViewRow
          icon="measure-distance"
          label="Distance 15.97 Å"
          description="SER 290 · A – PHE 281 · A"
          trailing={
            <>
              <Button variant="ghost" size="xs" icon="eye" title="Hide" />
              <Button variant="ghost" size="xs" icon="ellipsis" title="More" />
            </>
          }
        />
      </div>
      {form(measureOptions)}
      <Expandable title="Options for every measurement" variant="flat">
        {() => form(everyOptions)}
      </Expandable>
      <Expandable title="Kept whole" variant="flat" trailing="nothing" open>
        {() => <p style="margin: 0;">Keep the selection whole</p>}
      </Expandable>
    </ViewStack>
  );
}

const panel = (width: number, title: string, body: () => Child, height = 640) => (
  <Docked width={width} height={height}>
    <View
      title="Selection"
      view={() => (
        <ExpandableList>
          <Expandable title={title} open>
            {body}
          </Expandable>
        </ExpandableList>
      )}
    />
  </Docked>
);

export const Measure: Story = {
  render: () =>
    mocks(() => (
      <MockPage decides={decides} questions={questions}>
        {() => (
          <>
            <Place label="Proposed: options under the row, indented">
              {panel(280, 'Measure and label', () => (
                <MeasureBody kind="indent" />
              ))}
            </Place>
            <Place label="Proposed: options in a well (the alternative)">
              {panel(280, 'Measure and label', () => (
                <MeasureBody kind="well" />
              ))}
            </Place>
            <Place label="Proposed: long text, narrowest (180)">
              {panel(180, 'Measure and label', () => (
                <MeasureBody kind="indent" long />
              ))}
            </Place>
            <Place label="Today (for compare)">
              {panel(280, 'Measure and label', () => (
                <Today />
              ))}
            </Place>
          </>
        )}
      </MockPage>
    )),
};

export const Clipping: Story = {
  render: () =>
    mocks(() => (
      <MockPage decides={decides} questions={questions}>
        {() => (
          <>
            <Place label="Proposed: a cut’s options, the concise folds inside">
              {panel(
                280,
                'Clipping',
                () => (
                  <ClippingBody kind="indent" />
                ),
                760,
              )}
            </Place>
            <Place label="Proposed: in a well (the alternative)">
              {panel(
                280,
                'Clipping',
                () => (
                  <ClippingBody kind="well" />
                ),
                760,
              )}
            </Place>
            <Place label="Proposed: narrowest (180)">
              {panel(
                180,
                'Clipping',
                () => (
                  <ClippingBody kind="indent" />
                ),
                760,
              )}
            </Place>
          </>
        )}
      </MockPage>
    )),
};
