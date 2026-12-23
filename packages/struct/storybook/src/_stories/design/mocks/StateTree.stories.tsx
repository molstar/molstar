/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Mock: the state tree as a docked side panel with its rail icon, split as Scene: the tree above (its filter and +),
// the picked node's inspector below (its header, its Update form with the one action, then the node's actions folded:
// Clipping, Explode, Overpaint). Built on the patterns' tree and the mocks' folds and actions. States: a picked
// representation, empty, a long tree, a failed cell with Retry, narrow; dark beside light, right to left by the check.

import { derive } from '@molstar/core/reactive';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ActionFooter } from '@molstar/ui/components/action-footer/action-footer';
import { Button } from '@molstar/ui/components/button/button';
import { Expandable, ExpandableList } from '@molstar/ui/components/expandable/expandable';
import { ParamsForm } from '@molstar/ui/forms/params/params-form';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { For } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { ViewEmpty, ViewError, ViewHeading, ViewStack, ViewToolbar } from '@molstar/ui/components/view/blocks';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { longScene, type PatternNode } from '../../patterns/data.js';
import { PatternScene, SceneTree } from '../../patterns/scene.js';
import { ConciseFold, Docked, MockPage, mocks, Place, View } from './support.js';

const meta: Meta = { title: 'Viewer/Design/Mocks/State tree', parameters: { layout: 'fullscreen' } };
export default meta;
type Story = StoryObj;

const decides = [
  'the state tree is a docked side panel with its own rail icon (list-tree), one at a time with the others, resizable as every docked panel; never a wide page over the canvas.',
  'split as Scene: the tree above (a filter field and + on its toolbar, the rows with their eye and ⋯ on hover), the picked node’s inspector below; a second click on a row unpicks it.',
  'the inspector: the node’s name, its kind muted (“3D Representation”), its eye; then Update as a well with its form and its one action (Update, the accent; set defaults at the start).',
  'then the node’s actions under a heading, each a concise fold (Clipping, Explode, Overpaint …): unfolded, its form and its own Apply; nothing runs until Apply.',
  'a failed cell: its row marked (the alert icon, “Failed” in its facts), its inspector the error in place with Retry as an action; the message also posted once to the status line.',
  'empty: the tree says what goes here with Open a file; the inspector says to pick a node.',
];

const questions = [
  'the node’s actions folded under one heading (the mock) or each its own well like Update?',
  'the filter also matching transformer names and refs (today’s) or only labels?',
];

/** One structure's cells, from the file down (a cell's label and its facts, as the state tree shows them). */
function cells(failed?: boolean): PatternNode[] {
  return [
    { id: 'f', label: 'fixture:1cbs_full.bcif', icon: 'file' },
    { id: 'cif', parent: 'f', label: 'CIF File', icon: 'file-code' },
    { id: 'tr', parent: 'cif', label: '1CBS', facts: '1 model', icon: 'trajectory' },
    { id: 'm', parent: 'tr', label: 'Model 1', icon: 'box' },
    { id: 's', parent: 'm', label: '1CBS', facts: '1,213 elements', icon: 'structure', eye: true },
    { id: 'p', parent: 's', label: 'Polymer', facts: '1,091 elements', icon: 'box', eye: true },
    { id: 'pc', parent: 'p', label: 'Cartoon', icon: 'cartoon', eye: true, type: 'cartoon' },
    { id: 'l', parent: 's', label: 'Ligand', facts: '22 elements', icon: 'ligand', eye: true },
    { id: 'lb', parent: 'l', label: 'Ball & Stick', icon: 'ball-and-stick', eye: true, type: 'ball-and-stick' },
    { id: 'w', parent: 's', label: 'Water', facts: '100 elements', icon: 'box', eye: true },
    failed
      ? { id: 'wb', parent: 'w', label: 'Ball & Stick', facts: 'Failed', icon: 'circle-alert' }
      : { id: 'wb', parent: 'w', label: 'Ball & Stick', icon: 'ball-and-stick', eye: true, type: 'ball-and-stick' },
  ];
}

const open = ['f', 'cif', 'tr', 'm', 's', 'p', 'l', 'w'];

const kindOf = (n: PatternNode) =>
  n.type
    ? '3D Representation'
    : n.icon === 'structure'
      ? 'Structure'
      : n.icon === 'file'
        ? 'Data'
        : n.icon === 'circle-alert'
          ? '3D Representation'
          : 'Component';

const reprParams = {
  type: PD.Select(
    'cartoon',
    [
      ['cartoon', 'Cartoon'],
      ['ball-and-stick', 'Ball & Stick'],
      ['spacefill', 'Spacefill'],
    ],
    { label: 'Type' },
  ),
  colorTheme: PD.Select(
    'chain-id',
    [
      ['chain-id', 'Chain Id'],
      ['element-symbol', 'Element Symbol'],
    ],
    { label: 'Color theme' },
  ),
  sizeTheme: PD.Select(
    'uniform',
    [
      ['uniform', 'Uniform'],
      ['physical', 'Physical'],
    ],
    { label: 'Size theme' },
  ),
};

const clippingParams = {
  variant: PD.Select(
    'instance',
    [
      ['instance', 'Instance'],
      ['pixel', 'Pixel'],
    ],
    { label: 'Variant' },
  ),
  layers: PD.Numeric(1, { min: 1, max: 6, step: 1 }, { label: 'Groups' }),
};

const explodeParams = { distance: PD.Numeric(10, { min: 0, max: 50, step: 1 }, { label: 'Distance' }) };

const overpaintParams = {
  color: PD.Color(Color(0xd95f02), { label: 'Color' }),
  strength: PD.Numeric(100, { min: 0, max: 100, step: 1 }, { label: 'Strength' }),
};

const units = { distance: 'Å', strength: '%' };

/** One of the node's actions: a concise fold, its form and its own Apply. */
function NodeAction(props: { title: string; params: PD.Params }) {
  const form = new ParamsFormModel(props.params);
  return (
    <ConciseFold title={props.title}>
      {() => (
        <>
          <ParamsForm form={form} units={units} />
          <ActionFooter action={{ label: 'Apply', run: () => {} }} onReset={() => form.reset()} />
        </>
      )}
    </ConciseFold>
  );
}

/** The picked node's inspector: Update and the actions, or its failure with Retry. */
function NodeBody(props: { node: PatternNode }) {
  const n = props.node;
  if (n.icon === 'circle-alert')
    return (
      <ViewStack>
        <ViewError action={<Button icon="refresh-cw">Retry</Button>}>
          Could not build Ball & Stick: no atoms in Water’s selection.
        </ViewError>
      </ViewStack>
    );
  const form = new ParamsFormModel(reprParams as PD.Params, { type: n.type ?? 'cartoon' } as never);
  return (
    <ViewStack>
      <ExpandableList>
        <Expandable
          title="Update"
          open
          footer={() => <ActionFooter action={{ label: 'Update', run: () => {} }} onReset={() => form.reset()} />}
        >
          {() => <ParamsForm form={form} />}
        </Expandable>
      </ExpandableList>
      <ViewHeading>Actions</ViewHeading>
      <NodeAction title="Clipping" params={clippingParams as PD.Params} />
      <NodeAction title="Explode" params={explodeParams as PD.Params} />
      <NodeAction title="Overpaint" params={overpaintParams as PD.Params} />
    </ViewStack>
  );
}

function Inspector(props: { scene: PatternScene }) {
  const { scene } = props;
  return (
    <For
      each={derive(scene.picked, (p) => (p ? [p] : []))}
      fallback={() => (
        <View title="Inspector" closable={false} view={() => <ViewEmpty>Pick a node to edit it here.</ViewEmpty>} />
      )}
    >
      {(id) => {
        const n = scene.node(id)!;
        return (
          <View
            title={n.label}
            kind={kindOf(n)}
            closable={false}
            actions={() => (n.eye ? <Button variant="ghost" size="sm" icon="eye" title="Hide" rowState /> : null)}
            view={() => <NodeBody node={n} />}
          />
        );
      }}
    </For>
  );
}

/** The rail beside the docked panel (a stand-in): the views' icons, the state tree's pressed. */
function Rail() {
  const icons = ['layers', 'mouse-pointer-click', 'list-tree', 'images', 'download'] as const;
  return (
    <div
      role="toolbar"
      aria-label="Views"
      aria-orientation="vertical"
      style="display: flex; flex-direction: column; align-items: center; gap: var(--msui-space-1); flex: none; padding: var(--msui-space-2) var(--msui-space-1); background: var(--msui-surface); box-shadow: -1px 0 0 var(--msui-line);"
    >
      {icons.map((i) => (
        <Button
          variant="ghost"
          icon={i}
          title={
            i === 'list-tree'
              ? 'State tree'
              : i === 'layers'
                ? 'Scene'
                : i === 'images'
                  ? 'Snapshots'
                  : i === 'download'
                    ? 'Export'
                    : 'Selection'
          }
          pressed={i === 'list-tree' ? true : undefined}
        />
      ))}
    </div>
  );
}

/** The docked State tree beside its rail: the tree's frame (filter, +, the tree) over the inspector's. */
function StateTreePanel(props: { scene: PatternScene; width?: number; inspectorHeight?: number }) {
  return (
    <div style="display: flex; max-width: 100%; min-width: 0;">
      <Docked width={props.width ?? 280} height={680}>
        <View
          title="State tree"
          fill
          view={() => (
            <>
              <div style="flex: 1; min-height: 0; display: flex; flex-direction: column;">
                <View
                  title="State tree"
                  head="none"
                  closable={false}
                  fill
                  view={() => (
                    <>
                      <ViewToolbar label="State tree">
                        <TextInput
                          search
                          placeholder="Filter by label"
                          aria-label="Filter"
                          value={props.scene.query}
                          onInput={(v) => props.scene.query.set(v)}
                        />
                        <Button variant="ghost" icon="plus" title="Add a node under the picked one" />
                      </ViewToolbar>
                      <SceneTree scene={props.scene} />
                    </>
                  )}
                />
              </div>
              <div
                style={`flex: none; height: ${props.inspectorHeight ?? 360}px; display: flex; flex-direction: column;`}
              >
                <Inspector scene={props.scene} />
              </div>
            </>
          )}
        />
      </Docked>
      <Rail />
    </div>
  );
}

export const Panel: Story = {
  render: () =>
    mocks(() => (
      <MockPage decides={decides} questions={questions}>
        {() => (
          <>
            <Place label="Proposed: a representation picked">
              <StateTreePanel scene={new PatternScene(cells(), { open, picked: 'pc' })} />
            </Place>
            <Place label="Proposed: a failed cell, Retry">
              <StateTreePanel inspectorHeight={200} scene={new PatternScene(cells(true), { open, picked: 'wb' })} />
            </Place>
            <Place label="Proposed: empty">
              <StateTreePanel scene={new PatternScene([])} />
            </Place>
            <Place label="Proposed: a long tree (it scrolls; nothing picked)">
              <StateTreePanel
                scene={
                  new PatternScene([...cells(), ...longScene()], {
                    open: [...open, 's1', 's1-components', 's2', 's2-components', 's3'],
                  })
                }
              />
            </Place>
            <Place label="Proposed: narrowest (180)">
              <StateTreePanel width={180} scene={new PatternScene(cells(), { open, picked: 'pc' })} />
            </Place>
          </>
        )}
      </MockPage>
    )),
};
