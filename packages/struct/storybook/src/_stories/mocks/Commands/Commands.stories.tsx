/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Design mock: the command menu (commands.md: the menu, the sentence, own forms, the Options fold, results; ux-principles
// §7; packages.md: the params form) over a registry of Struct*-named stand-in commands. `@molstar/ui`'s real menu; every
// action runs `plugin.commands.run`. Deleted when the built view lands.

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { derive } from '@molstar/core/reactive';
import type { CommandValues } from '@molstar/ui/commands/types';
import { CommandMenu, type CommandMenuProps } from '@molstar/ui/components/command-menu/command-menu';
import { Button } from '@molstar/ui/components/button/button';
import { Icon } from '@molstar/ui/components/icon/icon';
import { installTooltips } from '@molstar/ui/components/tooltip/tooltip';
import { onCleanup, Show } from '@molstar/ui/dom';
import { state } from '@molstar/ui/state';
import { MockFrame, mock } from '../../support/mock-frame.js';
import { colorByForm, createMock, type MockContext, showAsForm } from './registry.js';

const meta: Meta = { title: 'Viewer/Design/Mocks/Commands' };
export default meta;

interface Setup {
  context?: Partial<MockContext>;
  /** Opens this command's sentence first, with these values and tail. */
  open?: [id: string, values?: CommandValues, tail?: string];
  menu?: Partial<Omit<CommandMenuProps, 'manager' | 'onClose' | 'forms'>>;
  width?: string;
  notes: readonly string[];
}

const forms = { 'representation.set': showAsForm, 'representation.color-by': colorByForm };

function Stage(props: Setup) {
  const { plugin, manager, context } = createMock(props.context);
  const open = state(true);
  const start = () => {
    if (props.open) manager.open(props.open[0], props.open[2], props.open[1]);
  };
  start();
  const flag = (key: 'loaded' | 'busy' | 'hasSelection', label: string) => (
    <Button
      size="xs"
      pressed={derive(context, (c) => c[key])}
      onClick={() => context.set({ ...context.value, [key]: !context.value[key] })}
    >
      {label}
    </Button>
  );
  return (
    <MockFrame plugin={plugin} width={props.width} notes={props.notes}>
      <div
        style="flex: 1; min-width: 0; display: grid; grid-template-rows: 1fr auto; background: var(--msui-surface-sunken);"
        ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      >
        <div style="position: relative; min-height: 0;">
          <Show when={open}>
            {() => (
              <CommandMenu manager={manager} onClose={() => open.set(false)} forms={forms} {...(props.menu ?? {})} />
            )}
          </Show>
        </div>
        <div
          style="display: flex; align-items: center; gap: var(--msui-space-2); flex-wrap: wrap; padding: var(--msui-space-2) var(--msui-space-3); font-size: var(--msui-text-xs);"
          data-mock="controls"
        >
          <strong>Mock controls</strong>
          <Button
            size="xs"
            icon={<Icon name="search" />}
            onClick={() => {
              start();
              open.set(true);
            }}
          >
            Open the command menu
          </Button>
          {flag('loaded', 'Structure loaded')}
          {flag('busy', 'A load is running')}
          {flag('hasSelection', 'Has a selection')}
        </div>
      </div>
    </MockFrame>
  );
}

const make = (setup: Setup): StoryObj => ({ render: () => mock(() => <Stage {...setup} />) });

/** The empty menu: Recent (once something ran), the groups (Load, Select, Camera), the rest under their categories. */
export const BrowsingEmpty = make({
  notes: [
    'check: empty menu lists the top-level groups (Browse) and the ungrouped commands under category captions; run something and reopen to see Recent.',
    'check: Undo and Keep this view are greyed with their reasons; "Structure loaded" toggled off greys most rows (picking one says why above the list).',
    'question: the groups are Load, Select and Camera only; commands.md lists Show as, Color by, Preset, Styles, Measure, Superpose, Export, View, Snapshots as groups too. A group of one command (Show as with its presets) is a click for nothing: is a group only for three or more commands?',
  ],
});

/** Inside Select: the shared mode as toggles under the head; the highlighted row counted. */
export const BrowsingGroup = make({
  menu: { group: 'select' },
  notes: [
    'check: the crumb names the group; ⌫ on the empty input goes up; the shared Mode (Replace, Add, Subtract, Intersect) sits under the head and goes to whichever command runs.',
    'check: rest on "Select all" for the browse delay: its count replaces its meta ("2 chains · 3,624 atoms").',
    'gap: selection.md names the group argument "set, add, remove, intersect" and the mock follows it; the stand-in has no live "selection.set" with an Address, only a target text: models.selection cannot be set from a target text without a reader (commands.md, Targets).',
  ],
});

/** A search: every command at any depth; an alias ("show") starts the sentence with the rest as its tail. */
export const Search = make({
  menu: { initial: 'col' },
  notes: [
    'check: typing "col" finds Color by (category Representation) with the matched letters marked; typing "show cartoon" starts Show as with the type filled.',
    'check: a preset ("Load structure from AlphaFold DB") is listed only when the text says more than the command alone ("load alpha").',
    'question: commands.md has the area "representation" and the sentence verbs "Show" and "Color"; the menu category is the area title ("Representation"), so Show as and Color by sit under one caption. Is that the intended caption, or "Look"?',
  ],
});

/** A sentence with a target: "Show [selection] as [cartoon]": keywords with counts, addresses, @nodes, a query to edit. */
export const SentenceTarget = make({
  open: ['superposition.by-chains'],
  notes: [
    'check: the target field lists keywords with counts, addresses and @s1; the last row is a query to edit (fill: nothing runs until taken as it is).',
    'check: the field hint says what can be typed, in the app\'s words; "onto" reads before the reference.',
    'gap: ux-principles §7 says the target field "shows the query language only while the text is a query"; the menu\'s format port has no slot for a second control (a language select): the language is part of the completion\'s label ("PyMOL: …") here.',
    'question: a target that resolves in two structures ("ambiguous") has no place in the format port: check returns one message. Should the format ask which (a choice), as the draft says, or fail with the hint?',
  ],
});

/** A query explained: the language it was read as, what it means, its count; the sentence runs it. */
export const QueryExplained = make({
  open: ['representation.set', { type: 'ball-and-stick' }, 'resn REA and chain A'],
  notes: [
    'check: the row reads "PyMOL: residue name REA in chain A · 1 residue · 20 atoms" as typed; Enter takes it and runs "Show … as Ball & stick".',
    'check: the preview port is set (see "preview" on the command) while the sentence is complete; nothing is drawn in this fake stage.',
    'gap: commands.md says the query is "explained"; the completion only has label and detail (one line). A longer explanation (the parsed query, a position for an error) has no place besides the error line; here the label carries a short reading.',
  ],
});

/** A target that matches nothing: not found, with the hint of what was searched; a broken query: the position. */
export const QueryNotFound = make({
  open: ['representation.set', { type: 'cartoon' }, 'chain Z'],
  notes: [
    'check: "chain Z" reads as a PyMOL query that matches nothing: the field error says "Nothing matches …" and the hint "Searched chains A, B …"; Enter does not run. Edit the text to "resn REA and (chain A" for a broken query with its position ("Unclosed “(” at position 14").',
    'gap: the format port distinguishes only "unreadable" and not-ok: not-found (parsed, matches nothing) and invalid (does not parse) look the same in the menu; commands.md gives them different result classes (`not-found`, `invalid`).',
    'gap: the run-time `not-found` from `plugin.commands.run` (a target that matched when typed and not at run time) arrives as a thrown message, not a field error on the target (`field` is in StructResult, not carried by the menu): try Show as with target "selection" after switching "Has a selection" off in the mock controls.',
  ],
});

/** Show as: the sentence plus its own grid of type choices; size, quality, opacity stay in the sentence and the fold. */
export const ShowAs = make({
  open: ['representation.set', { target: 'ligand' }],
  notes: [
    'check: the type choices (icon and word, 4 columns) are under the sentence; the input keeps the focus (←/→ move the pick while nothing is typed, Tab moves into the form); the type field draws no choices while it is active.',
    "check: opacity presets (40%, 70%, opaque) are the number's ready values; Size is optional and shows its default muted.",
    'check: picking a type sets `type` (a reshaping param): a type change keeps what carries over (opacity), as the Scene inspector does.',
    'gap: the choices are drawn from the type ids; the draft says a provider contributes a quick view (a choice with its own picture). The stand-in has no provider registry, so the icons are the nearest stock ones.',
  ],
});

/** Color by: themes grouped by category, painted as previews with legends; an extension theme with its own editor. */
export const ColorBy = make({
  open: ['representation.color-by', { target: 'polymer' }],
  notes: [
    "check: themes are grouped by category (Structure, Atoms, Confidence) and painted as swatches; each category's caption carries the picked theme's legend; the Uniform tile (dotted, painted in its color) is last: a press picks it and opens the color picker over the panel to set the color in place.",
    'gap: "painted on the structure as previews" (commands.md) needs the structure: the swatches here paint a fixed strip, not the person\'s structure. The preview port could draw it in 3D, but a swatch is a picture of the whole structure in that theme: who renders N swatches, and is that cached per structure?',
    'gap: the Uniform tile sets the theme to `uniform` and its color in place, but the color reaches no param: the `color` param is not in this command (commands.md has `representation.color` for it). Is the Uniform row part of Color by, or a link to Color?',
  ],
});

/** An extension theme (PAE, Model Archive): its swatch says whose it is and its own editor (the cut-off) shows under the strips. */
export const ColorByExtension = make({
  open: ['representation.color-by', { target: 'polymer', theme: 'ext:pae' }],
  notes: [
    "check: the PAE swatch carries (name in its tooltip and caption) the extension's name; with it active its editor (PAE cut-off, a slider) shows under the strips.",
    'check: the cut-off is a hidden param (`paeCutoff`) edited only by this form, so the sentence and the fold never offer it twice; the form writes it through `invocation.set`, so the run gets it.',
    'question: for a theme whose structure has no PAE data (a PDB entry), the swatch should be absent or blocked with a reason ("No PAE for 1CBS"), not offered; the menu\'s form has no per-choice `when`. Where does the registry ask?',
  ],
});

/** A non-flat command in the Options fold: a mapped union (Method) and an object list (Chain pairs). */
export const OptionsFoldNonFlat = make({
  open: ['superposition.by-chains', { target: 'B', reference: 'A' }],
  notes: [
    'check: the sentence holds target and reference; the Options fold (closed) holds Method (a mapped union: Rigid with iterations, cut-off, weights; TM-align with seed length) and Chain pairs (an object list: rows with "A → B", add, remove). Open it: it scrolls within the menu; its head summarizes what differs from the defaults.',
    'check: switch Method to TM-align: the params below re-render in place and keep what carries over; the object list adds and removes rows.',
    'gap: the draft says the fold\'s head "summarizes what differs" and the same command may also get a card (⌥↵); this command has no `view`, so no card is offered: when is a long form worth a card, and who decides?',
  ],
});

/** A blocked row with its reason: nothing loaded (and a load running). */
export const BlockedRows = make({
  context: { loaded: false },
  menu: { initial: 'o' },
  notes: [
    'check: with nothing loaded Show as, Color by, Superpose, Select, Frame, Undo are greyed with their reasons; picking one says the reason above the list.',
    'check: switch "Structure loaded" and "A load is running" on in the mock controls: commits are blocked with "A load is running; commits wait for it." and Load structure too; view commands (Frame) are not.',
    'question: commands.md says `view` and `read` runs go beside a running commit, but `when` is per command, not per effect: the stand-ins here copy the rule by hand. Should the manager derive the "load is running" block from `effect: commit`?',
  ],
});

/** A failure kept open: the sentence stays with the message and the hint. */
export const Failure = make({
  open: ['export.image', { width: 8192 }],
  notes: [
    'check: Enter runs Export image at 8192 px: the run fails (`failed`, `struct.export.too-large`), the sentence stays open with its message; ⌥↵ offers "Export › Image" (the command\'s `view`).',
    'gap: a failed run reaches the menu as a thrown error: only its message is shown. `StructResult.hint` is folded into the message here; the format and field errors show the hint on a line of its own, a failed run should too (and `field` should put the caret in the field it names).',
  ],
});

/** Narrow: the menu in a 360 px stage. */
export const Narrow = make({
  width: '360px',
  open: ['representation.color-by', { target: 'polymer' }],
  notes: [
    'check: the theme swatches wrap by whole tiles in a 360 px stage and the type choices stay 4 columns (labels wrap or fade); the sentence tokens wrap; the footer keys stay readable.',
    'gap: `Choices` takes a fixed `columns` (the form sets 4) and cannot change it by width; a narrow 2-column grid needs a width-aware `columns` (or the default auto-fit, which ignores the icon-and-word design of four across).',
  ],
});
