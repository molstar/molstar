/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, of } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { type Child } from '../../../dom/index.js';
import { Heading, Note, page, story, ThemePair } from '../../../_stories/support.js';
import { state } from '../../../state.js';
import { Icon } from '../../icon/icon.js';
import { installTooltips } from '../../tooltip/tooltip.js';
import { ActionFooter } from '../action-footer.js';

const meta: Meta = { title: 'Components/Action footer' };
export default meta;

// A block on a surface (styles §5): a row with an icon and a form row above the footer, so its reset sits in the icon
// slot and its info at the text column; the action's label ends at the inset.
function Block(props: { title: string; children: Child }) {
  return (
    <div style="display: grid; gap: var(--msui-space-1);">
      <Heading>{props.title}</Heading>
      <div class="msui-surface" style="width: 320px;">
        <div class="msui-row">
          <span class="msui-slot">
            <Icon name="camera" />
          </span>
          <span>Image</span>
        </div>
        <div class="msui-form">
          <label class="msui-label" htmlFor="story-af-name">
            Name
          </label>
          <input id="story-af-name" class="msui-control" value="s-102" />
        </div>
        {props.children}
      </div>
    </div>
  );
}

/**
 * A plain footer, one with reset and an info line, one with a secondary action, and a result kept (the info line says
 * it, its `x` clears it, Export again while there is one; Export makes it again); each echoes what it did.
 */
export const Layouts: StoryObj = {
  render: () =>
    story(() => {
      const last = state('none');
      const did = (what: string) => () => last.set(what);
      const saved = state(true);
      return (
        <div style={page}>
          <Block title="Plain">
            <ActionFooter action={{ label: 'Download', run: did('download') }} />
          </Block>
          <Block title="Reset and info">
            <ActionFooter action={{ label: 'Save', run: did('save') }} info="1920 × 1080 px" onReset={did('reset')} />
          </Block>
          <Block title="Secondary action">
            <ActionFooter
              action={{ label: 'Download', run: did('download') }}
              secondary={{ label: 'Copy', run: did('copy') }}
            />
          </Block>
          <Block title="A result kept">
            <ActionFooter
              action={{ label: 'Export', run: () => (saved.set(true), last.set('export')) }}
              info={derive(saved, (f) => (f ? 'Exported report.csv · 12 kB' : '120 rows'))}
              secondary={{ label: 'Export again', run: did('export again'), shown: saved }}
              dismiss={{
                label: 'Clear the result',
                onClick: () => (saved.set(false), last.set('clear')),
                shown: saved,
              }}
            />
          </Block>
          <Note>last: {last.asReadonly} (Enter in the field applies too)</Note>
        </div>
      );
    }),
};

/** Busy: applying shows a spinner and disables the action for 1.5 s; disabled: not possible yet, no spinner. */
export const States: StoryObj = {
  render: () =>
    story(() => {
      const busy = state(false);
      const apply = () => {
        busy.set(true);
        setTimeout(() => busy.set(false), 1500);
      };
      return (
        <div style={page}>
          <Block title="Busy (press Apply)">
            <ActionFooter
              action={{ label: 'Apply', run: apply }}
              busy={busy.asReadonly}
              secondary={{ label: 'Copy', run: () => {} }}
              onReset={() => {}}
            />
          </Block>
          <Block title="Disabled">
            <ActionFooter action={{ label: 'Apply', reason: 'Nothing to apply', run: () => {} }} />
          </Block>
        </div>
      );
    }),
};

/**
 * A disabled action that says why (`reason`): hover it, or Tab to it, and its tooltip says "Select something first."
 * (it stays focusable, `aria-disabled`, the reason its accessible description); tick "Something is selected" and it
 * applies, its own tooltip (`title`) instead. Then a footer with no apply action (a block that applies as it is
 * edited): set defaults and its info line only. Light and dark.
 */
export const DisabledReason: StoryObj = {
  render: () =>
    story(() => (
      <div style={page} ref={(el: HTMLElement) => installTooltips(el)}>
        <ThemePair>
          {() => {
            const selected = state(false);
            const last = state('none');
            return (
              <div style="display: grid; gap: var(--msui-space-2);">
                <Block title="Disabled, with its reason">
                  <ActionFooter
                    action={{
                      label: 'Apply',
                      reason: derive(selected, (s) => (s ? undefined : 'Select something first.')),
                      run: () => last.set('apply'),
                    }}
                    title="Color the selection"
                    info={derive(selected, (s) => (s ? '12 beads' : 'Nothing selected'))}
                    onReset={() => last.set('reset')}
                  />
                </Block>
                <label style="display: flex; gap: var(--msui-space-2); align-items: center;">
                  <input
                    type="checkbox"
                    onChange={(e) => selected.set((e.currentTarget as HTMLInputElement).checked)}
                  />
                  Something is selected
                </label>
                <Block title="No apply action">
                  <ActionFooter info="Applied as you edit" onReset={() => last.set('reset')} />
                </Block>
                <Note>last: {last.asReadonly}</Note>
              </div>
            );
          }}
        </ThemePair>
      </div>
    )),
};
