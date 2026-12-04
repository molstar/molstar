/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Mock: actions vs content. An action is a button (an icon, a label, hover, pressed, disabled with its reason); content
// is a row. Shown in Selection's header (the count once, every row on the start edge, the actions an action bar under
// the summary) and Measure's actions (Distance … Plane, the ones that need more points greyed with why), beside today's.

import { Button } from '@molstar/ui/components/button/button';
import { Expandable, ExpandableList } from '@molstar/ui/components/expandable/expandable';
import { Icon } from '@molstar/ui/components/icon/icon';
import type { Child } from '@molstar/ui/dom';
import { ViewEmpty, ViewHeading, ViewRow, ViewStack, ViewToolbar } from '@molstar/ui/shell/view-frame';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { ActionBar, ActionToolbar, Docked, Hint, type MockAction, MockPage, mocks, Place, View } from './support.js';

const meta: Meta = { title: 'Viewer/Design/Mocks/Actions vs content', parameters: { layout: 'fullscreen' } };
export default meta;
type Story = StoryObj;

const decides = [
  'an action is a Button in the control fill with its icon and its verb (a menu’s chevron after it); content is a ViewRow; nothing in between (no ghost text buttons in a body).',
  'a block’s actions are one toolbar row under the content they act on (the shared toolbar pattern, at control height, on the text column): plain actions as icon buttons (the verb their accessible name and tooltip), a menu action as a short labelled button with its chevron; groups a gap apart (the author, 2026-11-30: the grid took too much space).',
  'the icon buttons gain their labels where the panel is wide enough (the toolbar 400 px or more: a container query); at the narrowest the row wraps by whole buttons.',
  'the grid of labelled buttons (the first round) stays on the page as “Before” for compare.',
  'Selection’s header: the count once, as the summary row’s label (“8 residues · 64 atoms”); a line per structure says where, never the count again; the ⋯ (history, named selections) stays on the summary row.',
  'every row and the toolbar start on the panel’s text column (the summary’s icon, the structure lines, the buttons’ boxes).',
  'a disabled action stays focusable (aria-disabled), greyed, its reason its tooltip and description (“Needs 3 points, 2 picked”): ActionFooter’s rule for every action.',
  'pressed is the control-active fill with the selected edge (a menu open from Expand to, a tool on); hover the hover step; focus the ring.',
  'Measure’s kinds are actions (a press adds the measurement); its points and the measurements made are content rows.',
];

const questions = [
  'the action toolbar as a @molstar/ui part (`ViewToolbar` taking actions: icon buttons with a label from a width, menu buttons, groups; `Button`’s `reason` for disabled-with-why), or each view composing it?',
  'the toolbar’s buttons in the control fill (the mock) or ghost (a canvas toolbar’s look)?',
  'Focus and Clear in the toolbar (one place for every action), first, or on the summary row: the mock keeps them first in the toolbar.',
];

const selectionActions = (none: boolean): MockAction[] => {
  const reason = none ? 'Select something first' : undefined;
  return [
    { id: 'focus', label: 'Focus', icon: 'focus', reason, tip: 'Frame the selection and show what is around it' },
    { id: 'clear', label: 'Clear', icon: 'x', reason, tip: 'Clear the selection (Restore brings it back)' },
    { id: 'all', label: 'Select all', icon: 'squares-unite', groupStart: true, tip: 'Select every structure’s atoms' },
    { id: 'invert', label: 'Invert', icon: 'squares-exclude', reason, tip: 'Select what is not selected' },
    {
      id: 'expand',
      label: 'Expand to',
      short: 'Expand',
      icon: 'maximize-2',
      menu: true,
      groupStart: true,
      reason,
      tip: 'Residue, chain, entity, …',
    },
    { id: 'around', label: 'Around', icon: 'scan', menu: true, reason, tip: 'Within 5 Å, 8 Å, …' },
  ];
};

const more = () => (
  <Button variant="ghost" size="xs" icon="ellipsis" title="More: history, named selections" rowState />
);

/** The sections under the summary, closed (wells). */
function Sections(props: { open?: () => Child }) {
  return (
    <ExpandableList>
      <Expandable title="Color, transparency, glow">{() => null}</Expandable>
      <Expandable title="Show as">{() => null}</Expandable>
      <Expandable title="Measure and label" open={!!props.open} trailing="1">
        {() => props.open?.() ?? null}
      </Expandable>
      <Expandable title="Clipping">{() => null}</Expandable>
    </ExpandableList>
  );
}

/** Selection's header as proposed: the summary (content), then the action bar. */
function SelectionHeader(props: { label: string; lines: readonly [string, string][]; more?: number; grid?: boolean }) {
  return (
    <ViewStack>
      <div class="msui-list">
        <ViewRow icon="mouse-pointer-click" label={props.label} trailing={more()} />
        {props.lines.map(([s, where]) => (
          <ViewRow plain label={s} description={where} />
        ))}
        {props.more ? <ViewRow plain label={`and ${props.more} more structures`} /> : null}
      </div>
      {props.grid ? (
        <ActionBar label="Selection actions" actions={selectionActions(false)} />
      ) : (
        <ActionToolbar label="Selection actions" actions={selectionActions(false)} />
      )}
      <Sections />
    </ViewStack>
  );
}

function SelectionEmpty() {
  return (
    <ViewStack>
      <ViewEmpty action={<Button icon="mouse-pointer-click">Switch to Select</Button>}>
        <strong>Nothing selected</strong> Clicks on the canvas focus now. Switch to Select to pick atoms and residues.
      </ViewEmpty>
      <ActionToolbar label="Selection actions" actions={selectionActions(true)} />
      <Sections />
    </ViewStack>
  );
}

/** Today's header (for compare): ghost text buttons in the summary row and a row of them under it. */
function SelectionToday() {
  return (
    <ViewStack>
      <div class="msui-list">
        <ViewRow
          icon="mouse-pointer-click"
          label="8 residues"
          trailing={
            <>
              <Button variant="ghost" size="xs" rowState>
                Focus
              </Button>
              <Button variant="ghost" size="xs" rowState>
                Clear
              </Button>
            </>
          }
        />
        <ViewRow plain label="1TQN · 8 residues" />
      </div>
      <ViewToolbar label="Selection actions">
        <Button variant="ghost" size="xs">
          Select all
        </Button>
        <Button variant="ghost" size="xs">
          Invert
        </Button>
        <Button variant="ghost" size="xs">
          Expand to
          <Icon name="chevron-down" />
        </Button>
        <Button variant="ghost" size="xs">
          Around
          <Icon name="chevron-down" />
        </Button>
      </ViewToolbar>
      <Sections />
    </ViewStack>
  );
}

const measureActions = (picked: number): MockAction[] => {
  const needs = (n: number) => (picked >= n ? undefined : `Needs ${n} points, ${picked} picked`);
  return [
    { id: 'distance', label: 'Distance', icon: 'measure-distance', reason: needs(2), tip: 'Between points 1–2' },
    { id: 'angle', label: 'Angle', icon: 'measure-angle', reason: needs(3), tip: 'Points 1–3' },
    { id: 'dihedral', label: 'Dihedral', icon: 'rotate-3d', reason: needs(4), tip: 'Points 1–4' },
    { id: 'label', label: 'Label', icon: 'tag', tip: 'A label on the selection' },
    { id: 'orientation', label: 'Orientation', icon: 'axis-3d', tip: 'The selection’s principal axes' },
    { id: 'plane', label: 'Plane', icon: 'square', tip: 'The plane through the selection' },
  ];
};

/** Measure's body as proposed: the points (content), the kinds (actions), the measurements (content). */
function MeasureBody(props: { points: readonly string[]; added: readonly [string, string][]; grid?: boolean }) {
  return (
    <ViewStack>
      <ViewHeading>Points</ViewHeading>
      {props.points.length ? null : <Hint text="Pick points on the canvas: atoms, residues or a ligand." />}
      <div class="msui-list">
        {props.points.map((p, i) => (
          <ViewRow icon={<span>{i + 1}</span>} label={p} description="1TQN" />
        ))}
      </div>
      <ViewHeading>Measure</ViewHeading>
      {props.grid ? (
        <ActionBar label="Measure" actions={measureActions(props.points.length)} />
      ) : (
        <ActionToolbar label="Measure" actions={measureActions(props.points.length)} />
      )}
      {props.added.length ? <ViewHeading>Added</ViewHeading> : null}
      {props.added.length ? (
        <div class="msui-list">
          {props.added.map(([label, where]) => (
            <ViewRow
              icon="measure-distance"
              label={label}
              description={where}
              trailing={
                <>
                  <Button variant="ghost" size="xs" icon="eye" title="Hide" rowState={false} />
                  <Button variant="ghost" size="xs" icon="ellipsis" title="More" />
                </>
              }
            />
          ))}
        </div>
      ) : null}
    </ViewStack>
  );
}

/** Measure's body today (for compare): the kinds drawn as rows, like the points and the measurements. */
function MeasureToday() {
  const kind = (icon: Parameters<typeof ViewRow>[0]['icon'], label: string, what: string) => (
    <ViewRow icon={icon} label={label} description={what} />
  );
  return (
    <ViewStack>
      <ViewHeading>Points</ViewHeading>
      <div class="msui-list">
        <ViewRow icon={<span>1</span>} label="SER 290 [auth 311] · A" description="1TQN" />
        <ViewRow icon={<span>2</span>} label="PHE 281 [auth 302] · A" description="1TQN" />
      </div>
      <ViewHeading>Measure</ViewHeading>
      <div class="msui-list">
        {kind('measure-distance', 'Distance', 'points 1–2')}
        {kind('measure-angle', 'Angle', 'needs 3 points')}
        {kind('rotate-3d', 'Dihedral', 'needs 4 points')}
        {kind('tag', 'Label', 'of the selection')}
        {kind('axis-3d', 'Orientation', 'of the selection')}
        {kind('square', 'Plane', 'of the selection')}
      </div>
    </ViewStack>
  );
}

const twoPoints = ['SER 290 [auth 311] · A', 'PHE 281 [auth 302] · A'];
const added: [string, string][] = [['Distance 15.97 Å', 'SER 290 · A – PHE 281 · A']];

const selection = (width: number, body: () => Child, height = 380) => (
  <Docked width={width} height={height}>
    <View title="Selection" view={body} />
  </Docked>
);

export const Selection: Story = {
  render: () =>
    mocks(() => (
      <MockPage decides={decides} questions={questions}>
        {() => (
          <>
            <Place label="Proposed: 8 residues in one structure">
              {selection(280, () => (
                <SelectionHeader label="8 residues · 64 atoms" lines={[['1TQN', 'A 178–185']]} />
              ))}
            </Place>
            <Place label="Proposed: nothing selected (greyed with why)">
              {selection(280, () => (
                <SelectionEmpty />
              ))}
            </Place>
            <Place label="Proposed: long text, many structures">
              {selection(280, () => (
                <SelectionHeader
                  label="12 residues · 2 ligands · 1 water · 118 atoms"
                  lines={[
                    ['1TQN', 'A 178–185, A 301–309, HEM 501, HOH 612'],
                    ['1CBS', 'A 12–19'],
                    ['Cytochrome P450 3A4 (AlphaFold model)', 'A 50'],
                  ]}
                  more={4}
                />
              ))}
            </Place>
            <Place label="Proposed: narrowest (180)">
              {selection(180, () => (
                <SelectionHeader label="8 residues · 64 atoms" lines={[['1TQN', 'A 178–185']]} />
              ))}
            </Place>
            <Place label="Proposed: a wide panel (labels on the icons)">
              {selection(520, () => (
                <SelectionHeader label="8 residues · 64 atoms" lines={[['1TQN', 'A 178–185']]} />
              ))}
            </Place>
            <Place label="Before: the grid (for compare)">
              {selection(280, () => (
                <SelectionHeader label="8 residues · 64 atoms" lines={[['1TQN', 'A 178–185']]} grid />
              ))}
            </Place>
            <Place label="Today (for compare)">
              {selection(280, () => (
                <SelectionToday />
              ))}
            </Place>
          </>
        )}
      </MockPage>
    )),
};

export const Measure: Story = {
  render: () =>
    mocks(() => (
      <MockPage decides={decides} questions={questions}>
        {() => (
          <>
            <Place label="Proposed: 2 points picked, one distance added">
              {selection(
                280,
                () => (
                  <Sections open={() => <MeasureBody points={twoPoints} added={added} />} />
                ),
                560,
              )}
            </Place>
            <Place label="Proposed: nothing picked">
              {selection(
                280,
                () => (
                  <Sections open={() => <MeasureBody points={[]} added={[]} />} />
                ),
                560,
              )}
            </Place>
            <Place label="Proposed: narrowest (180)">
              {selection(
                180,
                () => (
                  <Sections open={() => <MeasureBody points={twoPoints} added={added} />} />
                ),
                560,
              )}
            </Place>
            <Place label="Proposed: a wide panel (labels on the icons)">
              {selection(
                520,
                () => (
                  <Sections open={() => <MeasureBody points={twoPoints} added={added} />} />
                ),
                560,
              )}
            </Place>
            <Place label="Before: the grid (for compare)">
              {selection(
                280,
                () => (
                  <Sections open={() => <MeasureBody points={twoPoints} added={added} grid />} />
                ),
                560,
              )}
            </Place>
            <Place label="Today (for compare)">
              {selection(
                280,
                () => (
                  <Sections open={() => <MeasureToday />} />
                ),
                560,
              )}
            </Place>
          </>
        )}
      </MockPage>
    )),
};

const states: MockAction[] = [
  { id: 'rest', label: 'At rest', icon: 'focus' },
  { id: 'hover', label: 'Hovered', icon: 'focus', forced: 'hover' },
  { id: 'pressed', label: 'Pressed', icon: 'maximize-2', menu: true, forced: 'pressed' },
  { id: 'focus', label: 'Focused', icon: 'focus', forced: 'focus' },
  { id: 'disabled', label: 'Disabled', icon: 'measure-angle', reason: 'Needs 3 points, 2 picked' },
];

export const States: Story = {
  render: () =>
    mocks(() => (
      <MockPage decides={decides} questions={questions}>
        {() => (
          <Place label="An action’s states: rest, hovered, pressed (a menu open), focused, disabled (its reason on hover)">
            {selection(
              280,
              () => (
                <ViewStack>
                  <ActionToolbar label="States" actions={states} />
                </ViewStack>
              ),
              160,
            )}
          </Place>
        )}
      </MockPage>
    )),
};
