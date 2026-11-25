/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The real Struct* plugin in the Storybook (storybook.md, Headless twins): the default spec, fixtures read through the read
// policy, a DOM canvas, a frame clock. The mocks swap onto it one by one (MOCKS1, MOCKS2); the fake plugin stays until then.

import { Button } from '@molstar/ui/components/button/button';
import { For } from '@molstar/ui/dom';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { mock } from '../support/mock-frame.js';
import { FixtureNames, FixtureNotes, type FixtureName, type RealPlugin } from '../support/real-plugin.js';
import { RealStage } from '../support/real-stage.js';

const meta: Meta = { title: 'Viewer/Design/Real plugin', parameters: { layout: 'fullscreen' } };
export default meta;
type Story = StoryObj;

const RealPluginNotes = [
  "check: the plugin is `createStructPlugin` over `DefaultStructPluginSpec()`; its canvas is attached to the stage by a DOM canvas host made in `support/real-plugin.ts` (the viewer's DOM ports are slice 2), its assets a fixture manager over `data/examples`, its clock the animation frame.",
  'check: every load below is the command `data.load-url` on `fixture:<name>`, origin `host`, judged by the read policy (`config.security`: `fixture:` and the listed hosts only; none here); the strip under the stage lists each run.',
  'gap: see `FakePluginGaps` in `support/real-plugin.ts` (each member of the fake plugin the real one lacks), checked by `real-plugin.test.ts`.',
];

/** The loaded roots and a button per fixture. */
const FixturePanel = (real: RealPlugin) => (
  <div style="display: flex; flex-direction: column; gap: var(--msui-space-3); padding: var(--msui-space-3); overflow: auto;">
    <strong>Scene</strong>
    <ul data-real="roots" style="margin: 0; padding-left: var(--msui-space-4);">
      <For each={real.plugin.models.scene.roots} by={(n) => n.id} fallback={() => <li>Nothing loaded.</li>}>
        {(n) => <li>{n.label}</li>}
      </For>
    </ul>
    <strong>Load a fixture</strong>
    {FixtureNames.map((name: FixtureName) => (
      <Button
        size="sm"
        title={FixtureNotes[name]}
        data-real={`load-${name}`}
        onClick={() => void real.loadFixture(name)}
      >
        {name}
      </Button>
    ))}
  </div>
);

export const Real: Story = {
  name: 'Real plugin',
  render: () =>
    mock(() => (
      <RealStage
        notes={RealPluginNotes}
        panel={FixturePanel}
        setup={async (real, isGone) => {
          if (isGone()) return;
          const r = await real.loadFixture('1cbs_full.bcif');
          if (!r.ok) throw new Error(r.message);
          if (isGone()) return;
          await real.plugin.settle();
        }}
      />
    )),
};
