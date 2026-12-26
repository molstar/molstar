/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { OptionsForm } from '../../../forms/params/options-form.js';
import { story } from '../../../_stories/support.js';
import type { CommandValues } from '../../types.js';
import { For, onCleanup, Show } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { Button } from '../../../components/button/button.js';
import { installTooltips } from '../../../components/tooltip/tooltip.js';
import { CommandMenu, type CommandMenuProps } from '../command-menu.js';
import { colorSwatches, fakeAssistant, prefixes, rowsOf, sampleManager, showAsForm, stub } from './sample.js';

/**
 * The command menu over a sample command set (a fake context, no viewer). Its columns are the foundations' (styles §5):
 * the head's icon in the slot at the inset over the rows' icons; what is typed, the command's title and the rows' text
 * on one column; captions xs on it too; rows 24px.
 */
const meta: Meta = { title: 'Components/Command menu' };
export default meta;

const stage =
  'position: relative; height: 600px; margin: var(--msui-space-4); border-radius: var(--msui-radius-lg); background: var(--msui-surface); overflow: hidden;';
const logStyle =
  'position: absolute; left: var(--msui-space-4); bottom: var(--msui-space-3); margin: 0; color: var(--msui-text-muted); font-size: var(--msui-text-xs);';

interface Setup {
  loaded?: boolean;
  /** Opens this command's sentence first, with these values. */
  open?: [id: string, values?: CommandValues, tail?: string];
  menu?: Partial<Omit<CommandMenuProps, 'manager' | 'onClose'>>;
  /** With a command whose part is not loaded (`stub`). */
  stub?: boolean;
}

/** The menu over a stage; it reopens from a button once closed, and the stage logs what ran. */
function Stage(props: Setup) {
  const { manager, log } = sampleManager({ loaded: props.loaded ?? true });
  if (props.stub) manager.register([stub()]);
  const open = state(true);
  const start = () => {
    if (props.open)
      manager.open(props.open[0], {
        ...(props.open[1] ? { values: props.open[1] } : {}),
        ...(props.open[2] ? { tail: props.open[2] } : {}),
      });
  };
  start();
  return (
    <div style={stage} ref={(el: HTMLElement) => onCleanup(installTooltips(el))}>
      <button
        type="button"
        class="msui-control"
        style="margin: var(--msui-space-3);"
        onClick={() => {
          start();
          open.set(true);
        }}
      >
        Open the command menu
      </button>
      <Show when={open}>
        {() => (
          <CommandMenu
            manager={manager}
            options={OptionsForm}
            onClose={() => open.set(false)}
            {...(props.menu ?? {})}
          />
        )}
      </Show>
      <p style={logStyle}>
        <For each={log}>{(l) => <span style="display: block;">{l}</span>}</For>
      </p>
    </div>
  );
}

const make = (setup: Setup): StoryObj => ({ render: () => story(() => <Stage {...setup} />) });

/** Empty: Recent (once something ran), the groups (Browse), then the commands by category; → opens a group. */
export const Browsing = make({ menu: { prefixes } });

/** Typed: every command at any depth, the matched letters marked; a direct alias ("show surface") first. */
export const Search = make({ menu: { initial: 'col', prefixes } });

/** A toggle that is on has a check after its title ("Grid"); run, it turns off and the menu opens without it. */
export const Toggle = make({ menu: { initial: 'grid' } });

/** Ways into a command with names of their own: "Side view", "Top view" of "Set the camera"; picked, they run. */
export const PresetsByName = make({ menu: { initial: 'view' } });

/** Inside a group with a shared argument: the mode as toggles; the highlighted row counted ("3 beads"). */
export const GroupWithSharedMode = make({ menu: { group: 'select' } });

/**
 * A sentence: the caret in the active field's token (a selection, with its completions and hint), a select, a number
 * with its presets and range, an optional field showing its default; the Options fold closed under the list.
 */
export const Sentence = make({ open: ['look.show'] });

/** The sentence with values set; the fold says what differs from the defaults. */
export const OptionsFold = make({
  open: ['look.show', { what: 'clusters', type: 'dots-and-lines', quality: 'high', opacity: 0.6 }],
});

/** A command's own form: the drawings as tiles for its `type` field, under the sentence. */
export const OwnForm = make({ open: ['look.show', { what: 'A' }], menu: { forms: { 'look.show': showAsForm } } });

/** A field editor by format: every `color` field gets the swatch grid in place of the choices (←/→ move). */
export const FieldEditorByFormat = make({
  open: ['look.color', { what: 'clusters' }],
  menu: { fieldViews: { color: colorSwatches } },
});

/** `?` help: the prefixes (picking one types it), then the commands with keys. */
export const PrefixesAndHelp = make({ menu: { initial: '?', prefixes } });

/** A prefix's own list (`@` the scene). */
export const Prefix = make({ menu: { initial: '@', prefixes } });

/** A text that is itself something to act on (a sample's id): its own row first, above what the search finds. */
export const RowsFromText = make({ menu: { initial: 's-103', rowsOf } });

/** Nothing loaded: rows that cannot run say why, greyed; picking one says it above the list. */
export const BlockedRows = make({ loaded: false, menu: { initial: 'o' } });

/** A run that fails keeps the sentence open with its error; ⌥↵ offers the command's place in the UI. */
export const Failure = make({ open: ['look.failing'] });

/** The Ask row: ↵ asks when no command matches; "paint the clusters red" proposes Color…, filled in. */
export const Assistant = make({ menu: { initial: 'paint the clusters red', assistant: fakeAssistant() } });

/** No model set up: a quiet way to the setup. */
export const AssistantNotSetUp = make({ menu: { assistant: fakeAssistant(false) } });

/**
 * A command's values as rows (commands §5.6): typed with the command's words, one row per value of its source select
 * ("Download sample · Main archive"; Model DB is a preset of its own, so it has no second row). Enter on one opens
 * the command with that value, its form since a field is still required.
 */
export const ValuesAsRows = make({ menu: { initial: 'download sample archive' } });

/**
 * Opened for an item (strand B): its rows act on it. "Label the strand" runs at once on B, "Cut the strand" says why B
 * cannot be cut; for strand A its sentence starts with A.
 */
export const OpenedForAnItem = make({ menu: { group: 'strand', values: { strand: 'B' } } });

/**
 * A command whose part is not loaded and that does not say what it takes ("Show the envelope"): picked, the menu says that
 * it loads (a second here), then asks, as the next pick does at once.
 */
export const NotLoaded = make({ stub: true, menu: { initial: 'envelope' } });

/** Opened for one command from elsewhere: Esc closes the menu. */
export const Direct = make({ open: ['file.download'], menu: { direct: true } });

/** Buttons of actions that name a command: the tip with the key; greyed with the reason, said on a press; a label or the icon alone; a toggle's pressed while on. */
export const ActionButtons: StoryObj = {
  render: () =>
    story(() => {
      const { manager, context } = sampleManager({ loaded: false });
      return (
        <div
          style="display: flex; gap: var(--msui-space-2); align-items: center; padding: var(--msui-space-5);"
          ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
        >
          <Button action={{ command: 'view.reset' }} source={manager} labelled />
          <Button action={{ command: 'edit.remove' }} source={manager} labelled />
          <Button action={{ command: 'file.open' }} source={manager} />
          <Button action={{ command: 'view.reset' }} source={manager} size="sm" variant="ghost" />
          <Button action={{ command: 'view.grid' }} source={manager} labelled />
          <button
            type="button"
            class="msui-control"
            onClick={() => context.set({ ...context.value, loaded: !context.value.loaded })}
          >
            Toggle loaded
          </button>
        </div>
      );
    }),
};
