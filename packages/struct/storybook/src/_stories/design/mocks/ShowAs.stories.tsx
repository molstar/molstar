/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Mock: Show as merged with Make a component. One card: the type (the common types as the strip under its caption),
// where it goes (Add, Replace, New component), for a new component its name (filled from the selection's short
// description) and a type that may be None; one Apply; the hint that a representation is removed in Scene. The canvas's
// selection bar's Show as opens the panel at this card.

import { derive, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ActionFooter } from '@molstar/ui/components/action-footer/action-footer';
import { Button } from '@molstar/ui/components/button/button';
import { Expandable, ExpandableList } from '@molstar/ui/components/expandable/expandable';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { Segmented, type SegmentedOption } from '@molstar/ui/components/segmented/segmented';
import { onCleanup, Show } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { ViewRow } from '@molstar/ui/components/view/row';
import { ViewStack } from '@molstar/ui/components/view/blocks';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Docked, Hint, MockPage, Molecule, mocks, Place, Stage, View } from './support.js';

const meta: Meta = { title: 'Viewer/Design/Mocks/Show as', parameters: { layout: 'fullscreen' } };
export default meta;
type Story = StoryObj;

const decides = [
  'Show as and Make a component are one card, “Show as”: the type first, then where it goes, then one Apply; Make a component’s card goes.',
  'the type is said once: the common types’ strip without a caption (its icons’ tooltips name them), then the form’s Type row, a select of every type, naming the value (the author, 2026-11-30: Type was said twice).',
  'where it goes is a form row labelled Action, under Type in the same form: a select of Add (beside what is shown), Replace (what the selection is shown as), New component; three choices as segments do not fit the value column at 280.',
  'New component shows a Name row filled from the selection’s short description (“1TQN A 178–185”, Scene’s row words), and the type strip gains None (a component with no representation), shown only there.',
  'Apply names what happens: Add, Replace, Make component; greyed with why while nothing is selected.',
  'a muted hint under the form: a representation is removed from its row in Scene, with a link that opens Scene at it.',
  'the selection bar’s Show as opens this card in the Selection panel (as its Color opens Color’s), not the command menu.',
];

const questions = [
  'answered (built, SELECTION): Action a select, as the mock; the selection bar’s Show as opens this card; Make a component’s card gone.',
  'Replace: replace every representation of the selection’s components, or only the ones of the picked type’s kind? (built: `representation.set`’s replace, unchanged)',
];

type Where = 'add' | 'replace' | 'new';

const types = (none: boolean): SegmentedOption<string>[] => [
  ...(none ? [{ value: 'none', label: 'None', icon: 'ban' as const }] : []),
  { value: 'cartoon', label: 'Cartoon', icon: 'cartoon' },
  { value: 'ball-and-stick', label: 'Ball & stick', icon: 'ball-and-stick' },
  { value: 'spacefill', label: 'Spacefill', icon: 'spacefill' },
  { value: 'molecular-surface', label: 'Molecular surface', icon: 'surface' },
  { value: 'putty', label: 'Putty', icon: 'worm' },
];

const whereOptions: SegmentedOption<Where>[] = [
  { value: 'add', label: 'Add' },
  { value: 'replace', label: 'Replace' },
  { value: 'new', label: 'New component' },
];

const allTypes: [string, string][] = [
  ['none', 'None'],
  ['cartoon', 'Cartoon'],
  ['ball-and-stick', 'Ball & stick'],
  ['spacefill', 'Spacefill'],
  ['gaussian-surface', 'Gaussian surface'],
  ['molecular-surface', 'Molecular surface'],
  ['putty', 'Putty'],
];

const applyLabel: Record<Where, string> = { add: 'Add', replace: 'Replace', new: 'Make component' };

/** The merged card's body and its footer. */
function ShowAsCard(props: { where: Where; type: string; name?: string; nothing?: boolean }) {
  const where = new State<Where>(props.where);
  const type = new State(props.type);
  const isNew = derive(where, (w) => w === 'new');
  // one form: Type, Action, and the new component's Name (shown only for Component)
  const form = new ParamsFormModel({
    type: PD.Select(props.type, allTypes, { label: 'Type' }),
    action: PD.Select(
      props.where,
      whereOptions.map((o): [string, string] => [o.value, o.label]),
      { label: 'Action' },
    ),
    name: PD.Text(props.name ?? '1TQN A 178–185', {
      label: 'Name',
      hideIf: (v: { action: string }) => v.action !== 'new',
    }),
  } as PD.Params);
  // the strip and the select are one value
  const subs = [
    form.values.subscribe((v) => where.set(v.action as Where)),
    type.subscribe((t) => form.set('type' as never, t as never)),
    form.values.subscribe((v) => type.set(v.type as string)),
    where.subscribe((w) => {
      if (w !== 'new' && type.value === 'none') type.set('cartoon');
    }),
  ];
  onCleanup(() => {
    for (const s of subs) s.unsubscribe();
  });
  return (
    <Expandable
      title="Show as"
      open
      footer={() => (
        <ActionFooter
          label={derive(where, (w) => applyLabel[w])}
          disabled={!!props.nothing}
          reason={props.nothing ? 'Select something first' : undefined}
          onApply={() => {}}
        />
      )}
    >
      {() => (
        <ViewStack>
          <Show when={isNew}>
            {() => <Segmented size="lg" iconOnly aria-label="Type" options={types(true)} value={type} />}
          </Show>
          <Show when={derive(isNew, (n) => !n)}>
            {() => <Segmented size="lg" iconOnly aria-label="Type" options={types(false)} value={type} />}
          </Show>
          <ParamsForm form={form} />
          <Hint text="A representation is removed from its row in" link="Scene" after="." />
        </ViewStack>
      )}
    </Expandable>
  );
}

function Panel(props: { width?: number; card: () => unknown; nothing?: boolean }) {
  return (
    <Docked width={props.width ?? 280} height={460}>
      <View
        title="Selection"
        view={() => (
          <ViewStack>
            <div>
              {props.nothing ? (
                <ViewRow plain label="Nothing selected" />
              ) : (
                <ViewRow icon="mouse-pointer-click" label="8 residues · 64 atoms" />
              )}
            </div>
            <ExpandableList>
              <Expandable title="Color, transparency, glow">{() => null}</Expandable>
              {props.card() as never}
              <Expandable title="Measure and label">{() => null}</Expandable>
            </ExpandableList>
          </ViewStack>
        )}
      />
    </Docked>
  );
}

/** The canvas's selection bar (a stand-in), its Show as pressed: it opened the panel at the card. */
function SelectionBar() {
  return (
    <Stage width={340} height={460}>
      <div style="flex: 1; display: grid; place-items: center;">
        <Molecule size={200} />
      </div>
      <div style="position: absolute; inset-inline: var(--msui-space-3); bottom: var(--msui-space-3); display: flex; justify-content: center;">
        <div class="mk-toast" role="toolbar" aria-label="Selection">
          <span class="mk-toast-text">8 residues</span>
          <Button variant="ghost" size="sm" icon="palette" title="Color" />
          <Button variant="ghost" size="sm" icon="spacefill" title="Show as: opens Selection at Show as" pressed />
          <Button variant="ghost" size="sm" icon="eye-off" title="Hide" />
          <Button variant="ghost" size="sm" icon="x" title="Clear" />
        </div>
      </div>
    </Stage>
  );
}

export const Card: Story = {
  render: () =>
    mocks(() => (
      <MockPage decides={decides} questions={questions}>
        {() => (
          <>
            <Place label="Proposed: Add (the default)">
              <Panel card={() => <ShowAsCard where="add" type="spacefill" />} />
            </Place>
            <Place label="Proposed: Replace">
              <Panel card={() => <ShowAsCard where="replace" type="ball-and-stick" />} />
            </Place>
            <Place label="Proposed: New component, its name filled">
              <Panel card={() => <ShowAsCard where="new" type="cartoon" />} />
            </Place>
            <Place label="Proposed: New component, type None">
              <Panel card={() => <ShowAsCard where="new" type="none" />} />
            </Place>
            <Place label="Proposed: nothing selected (Apply greyed with why)">
              <Panel nothing card={() => <ShowAsCard where="add" type="cartoon" nothing />} />
            </Place>
            <Place label="Proposed: long name, narrowest (180)">
              <Panel
                width={180}
                card={() => (
                  <ShowAsCard where="new" type="cartoon" name="Cytochrome P450 3A4 A 178–185, A 301–309, HEM 501" />
                )}
              />
            </Place>
            <Place label="Proposed: the selection bar’s Show as opens the card">
              <div style="display: flex; flex-wrap: wrap; gap: var(--msui-space-2); min-width: 0;">
                <SelectionBar />
                <Panel card={() => <ShowAsCard where="add" type="spacefill" />} />
              </div>
            </Place>
          </>
        )}
      </MockPage>
    )),
};
