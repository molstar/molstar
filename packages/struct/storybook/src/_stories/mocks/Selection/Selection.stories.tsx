/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Mock: the selection bar, Restore after a clear, the selection history, named selections, the atom menu and the
// gesture matrix on a fake canvas (selection.md, views.md Selection, ux-principles.md, interaction.md). Deleted when the
// built view lands; no package imports it.

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { onCleanup } from '@molstar/ui/dom';
import { ViewRow, ViewStack } from '@molstar/ui/shell/view-frame';
import { mock, MockFrame } from '../../support/mock-frame.js';
import { isMac, residues, SelectionMock } from './selection-mock.js';
import { PanelFrame, SelectionPanel, SelectionStage } from './selection-views.js';

const meta: Meta = { title: 'Viewer/Design/Mocks/Selection' };
export default meta;

const range = (chain: string, from: number, to: number) =>
  residues.filter((r) => r.chain === chain && !r.ligand && r.num >= from && r.num <= to).map((r) => r.id);

const mod = isMac() ? 'Cmd' : 'Ctrl';

function Play(props: {
  setup?: (m: SelectionMock) => void;
  notes: readonly string[];
  compact?: boolean;
  width?: string;
  panel?: boolean;
  before?: (m: SelectionMock) => import('@molstar/ui/dom').Child;
}) {
  const m = new SelectionMock();
  onCleanup(() => m.dispose());
  props.setup?.(m);
  return (
    <MockFrame plugin={m.plugin} width={props.width} height="520px" notes={props.notes}>
      {props.before?.(m)}
      <SelectionStage mock={m} compact={props.compact} />
      {props.panel === false ? null : <SelectionPanel mock={m} />}
    </MockFrame>
  );
}

const select = (m: SelectionMock, ids: readonly string[]) => m.run('selection.set', m.setArgs(ids));

/** Nothing selected, Select mode: no bar, the panel says how to start; the sections wait, greyed with the reason. */
export const Empty: StoryObj = {
  render: () =>
    mock(() => (
      <Play
        notes={[
          'check: no selection bar while nothing is selected (chrome appears with what it acts on)',
          'check: the panel says "Click atoms or residues, or type a target"; every section keeps its place and its Apply is disabled, its footer saying "Select something first"',
          'gap: ActionFooter has no disabled reason (a tooltip); the footer line says it instead',
          'check: a click on empty canvas with nothing selected runs selection.clear (unchanged) and shows no Restore',
          'check: Escape with nothing selected does nothing and never resets the camera',
          'gap: models.selection lacks mode and granularity (the draft puts granularity on the model); the mock keeps both beside the fake and sets them through selection.set-mode and selection.set-granularity',
          'gap: models.hover is set by the pick bridge, not by a command; a hover.set per pointer move would fill the commands strip, so the mock keeps the hover label local',
        ]}
      />
    )),
};

/** Nothing selected, Interact mode: clicks focus; the panel offers to switch ("Select on the canvas"). */
export const EmptyInteract: StoryObj = {
  render: () =>
    mock(() => (
      <Play
        setup={(m) => m.run('selection.set-mode', { mode: 'interact' })}
        notes={[
          'check: the hint says clicks focus now and offers "Select on the canvas", which runs selection.set-mode and the hint changes to the Select one',
          'check: a plain click focuses a residue and never selects; Shift+click or Cmd/Ctrl+click selects',
          'question: should the Select-mode hint also offer an action (type a target, which opens the command menu), or is the line enough?',
        ]}
      />
    )),
};

/** Eight residues selected: the summary and the folded sections, the bar with its quick subset. */
export const Selected: StoryObj = {
  render: () =>
    mock(() => (
      <Play
        setup={(m) => select(m, range('A', 5, 12))}
        notes={[
          'check: the panel title is Selection with the summary as its kind ("8 residues · 64 atoms"), a line per structure, Focus, Clear and the menu (…) in the header; one section open (Color, transparency, glow), the rest folded',
          'check: Apply in each section runs its command with target { select: { selection: true } } (see the commands strip) and the footer says what it acted on ("Colored 8 residues")',
          'check: the bar is a toolbar pill: the summary as a menu (structures, Focus, Make a component, Measure, Clip…, More in Selection), then Color, Show as, Hide, Clear; Color and Show as open the Selection tab with their section expanded (Color, transparency, glow; Show as), the one exception to the command-menu rule: the selection has a panel of its own',
          'check: Hide dims the residues and runs representation.hide; Unfocus appears in the bar while focused (double-click a residue)',
          'check: the (…) menu holds Previous selection, History, Named selections (Apply, Remove, Save as…), Invert, Expand, Around: the body stays the actions',
          "check: the bar's Color opens the Selection tab (the view.show-section command) with Color, transparency, glow expanded and the others folded; Show as the same with Show as",
          'gap: a preset target has no hidden form in the menu; the commands carry the selection as a hidden target param (default selection) and run with { select: { selection: true } }',
          'gap: the section\'s "(1) layers" meta and the footer info are text only; Expandable has no muted meta style of its own to check against',
          'gap: ShellViewDef.heading is a string or a view, not a state, so the title stays "Selection" and the summary rides in the kind slot',
          'question: representation.hide (views.md, the bar) and representation.set-visibility (ux-principles.md, the matrix) name the same action; the mock uses representation.hide',
          'question: representation.color is replaced by representation.add-layer { kind: color | transparency | glow | material } (the layers model); commands.md names representation.color, so which is it?',
          'gap: Address in support/fake-plugin.ts lacks { selection: true }; the mock casts it. models.layers is kept beside the fake',
          'question: the bar\'s summary menu rows Make a component, Measure and Clip… open their sections here (a More) rather than run a command; the bar is "the quick subset", so should they run with defaults instead?',
          'gap: SelectionSummary carries no elements (the real model has a bundle per structure); the mock reads the selected residues from a hidden ids field on the summary',
        ]}
      />
    )),
};

/** The selection was cleared: "Selection cleared · Restore" in the bar's place (selection.previous). */
export const ClearedAndRestored: StoryObj = {
  render: () =>
    mock(() => (
      <Play
        setup={(m) => {
          select(m, range('A', 5, 12));
          select(m, range('B', 2, 6));
          m.clear();
        }}
        notes={[
          'check: the bar is replaced by "Selection cleared · Restore" for restoreToastMs (8 s)',
          'check: Restore runs selection.previous and brings the newest earlier selection (B:2-6, "5 residues"); an older one is History in the panel\'s (…) menu',
          'gap: no toast with a countdown in @molstar/ui; the Restore pill is a toolbar button and the 8 s runs without a visible line',
          "check: after the toast ends the history still has the entries (History in the panel's (…) menu)",
          'check: Shift+click and Cmd/Ctrl+click replace nothing; a plain click replaces the selection and pushes the old one onto the history',
          'check: a drag (rotate) never clears: press on empty canvas and drag past the slop; a gesture line says so',
          'gap: selection.previous restores only the newest entry; the History menu restores an older one through a selection.restore stand-in (index), which the commands draft lacks',
        ]}
      />
    )),
};

/** Right-click (a long press on touch) on a residue: the atom menu; on empty canvas: the canvas menu. */
export const AtomMenu: StoryObj = {
  render: () =>
    mock(() => (
      <Play
        setup={(m) => select(m, range('A', 5, 12))}
        notes={[
          'check: right-click a residue (in either mode): its label, Select, Add to selection, Focus, Show surroundings, Color…, Show as…, Measure from here, Make a component, Copy address, then the extension row',
          'check: Color… offers the residue and its chain (the ligand has no chain row); each opens swatches',
          'check: right-click empty canvas: Reset camera, Back, Select all, Clear selection, Screenshot',
          'check: touch: a press held 500 ms opens the same menu on release (use the browser device toolbar)',
          'gap: the context menu has no title row; a disabled first row with the hovered label stands in',
          'gap: Color… per the matrix offers "the hovered residue, chain and entity"; the fake has one entity, so only residue and chain are mocked',
          'question: selection.md lists selection.set/.add/.remove/.toggle/.invert/.expand/.around/.clear but the matrix runs selection.extend for Shift+click; the mock runs selection.extend for Shift+click and selection.add for the menu row',
          'question: the menu also lists "Validation: 2 issues…" as an extension row; where does a menu row\'s command id come from (a StructFeature entry, extensions.md)?',
        ]}
      />
    )),
};

/** Select against Interact mode, the click slop, and the gesture matrix next to the canvas. */
export const Modes: StoryObj = {
  render: () =>
    mock(() => {
      const m = new SelectionMock();
      onCleanup(() => m.dispose());
      m.run('selection.set-mode', { mode: 'interact' });
      return (
        <MockFrame
          plugin={m.plugin}
          height="520px"
          notes={[
            'check: Select mode: click selects, Shift+click extends from the last picked, Cmd/Ctrl+click toggles, double-click focuses, click on empty clears (with Restore)',
            'check: Interact mode: a plain click focuses and never selects; Shift+click and Cmd/Ctrl+click select; click on empty does nothing',
            'check: a press that moves less than the slop (4 px; 10 on touch) is a click, past it a rotate that changes nothing: set the slop below and try a small drag',
            'check: Picks Residue or Chain sets what a click means (chain: the whole chain of the picked residue)',
            'question: a double-click fires two single clicks (two selection.set) before focus.set; should the first click wait, or is the repeat harmless?',
            'question: Shift+click with no earlier pick has no range start; the mock treats it as a plain click. The matrix says "from the last picked"',
            'gap: models has no picked residue (the range start, "last picked"); the mock keeps it in the canvas',
          ]}
        >
          <SelectionStage mock={m} />
          <PanelFrame
            title="Gestures"
            width={320}
            body={() => (
              <ViewStack>
                <div class="msui-block">
                  <Segmented<number>
                    label="Click slop (px)"
                    options={[
                      { value: 4, label: '4' },
                      { value: 10, label: '10' },
                      { value: 24, label: '24' },
                    ]}
                    value={m.slopPx}
                  />
                </div>
                <div>
                  {[
                    ['click', 'Select: selection.set · Interact: focus.set'],
                    ['Shift+click', 'selection.extend (both)'],
                    [`${mod}+click`, 'selection.toggle (both)'],
                    ['double-click', 'focus.set (both)'],
                    ['right-click', 'the atom menu (both)'],
                    ['click, empty', 'Select: selection.clear · Interact: nothing'],
                    ['drag past slop', 'rotate only (both)'],
                    ['Escape', 'selection.clear (both)'],
                  ].map(([g, a]) => (
                    <ViewRow icon="mouse-pointer-2" label={g} description={a} />
                  ))}
                </div>
              </ViewStack>
            )}
          />
        </MockFrame>
      );
    }),
};

/** Named selections: save the selection, apply one, remove one; the address is the stored form. */
export const NamedSelections: StoryObj = {
  render: () =>
    mock(() => (
      <Play
        setup={(m) => {
          select(m, range('A', 5, 12));
          m.run('selection.save-named', { name: 'Active site' });
          select(m, ['A:200']);
          m.run('selection.save-named', { name: 'Retinoic acid' });
          select(m, [...range('A', 1, 3), ...range('B', 4, 9)]);
        }}
        notes={[
          'check: open the (…) menu in the panel header: Named selections lists Active site and Retinoic acid, each with Apply and Remove, then Save as…; History lists the earlier selections (Restore by pressing one)',
          'check: Save as… opens a name row under the summary; Save stores the selection as an address list (author numbering); saving needs a selection and a name (blocked and invalid are typed results, never a throw)',
          'check: Apply replaces the selection (selection.apply-named, which the history keeps); with nothing selected Save as… is disabled and says why',
          'question: the summary menu is the one place for history and named selections (the draft); should the target field and the Select group offer them too (selection.md says so), or only the menu?',
          'question: saving under an existing name replaces it silently here; the draft is silent (ambiguous, confirm, or rename?)',
          'gap: the named selection list has no model in the fake plugin (plugin.models.selection.named); the mock keeps it beside the fake',
        ]}
      />
    )),
};

/** A selection spanning five structures: the first three named, the rest counted (viewerSpec.selection.namedStructures). */
export const Crowded: StoryObj = {
  render: () =>
    mock(() => (
      <Play
        setup={(m) => {
          m.extraStructures = 4;
          for (let i = 0; i < 13; i++) select(m, range('B', 1 + (i % 6), 4 + (i % 12)));
          select(m, [...range('A', 1, 24), ...range('B', 1, 16)]);
        }}
        notes={[
          'check: the summary names the first three structures and counts the rest ("+ 2 more structures"), in the panel and in the bar menu',
          "check: the history is bounded (config.selection.historySize, 10): twelve replaced selections leave ten entries, listed in the (…) menu's History submenu",
          'gap: the count by structure comes from the summary only; there is no per-structure "show all" row (EC-72) and no way to name which structures a count hides',
        ]}
      />
    )),
};

/** A narrow stage: the bar's actions fold to icons; the panel is a sheet elsewhere (not shown). */
export const Narrow: StoryObj = {
  render: () =>
    mock(() => (
      <Play
        compact
        panel={false}
        width="380px"
        setup={(m) => select(m, range('A', 5, 12))}
        notes={[
          'check: at 380 px the bar keeps the summary button and shows Color, Show as, Hide and Clear as icons with tooltips',
          'check: the mode strip stays over the canvas; touch targets are the compact size',
          'check: the toast takes the same corner as the bar',
          "question: below viewerSpec.layout.compactBelowPx, does the select button's menu stay as it is, or do Select and Picks fold into the toolbar's Tools menu (views.md)?",
        ]}
      />
    )),
};

/** Colors applied to two selections: the layers list under the Color section, one removed. */
export const ColorApplied: StoryObj = {
  render: () =>
    mock(() => (
      <Play
        setup={(m) => {
          select(m, range('A', 5, 12));
          m.run('representation.add-layer', m.selArgs({ kind: 'color', color: '#e15759' }));
          m.run('representation.add-layer', m.selArgs({ kind: 'transparency', amount: 0.4 }));
          select(m, range('B', 2, 8));
          m.run('representation.add-layer', m.selArgs({ kind: 'color', theme: 'residue-name' }));
          m.run('representation.add-layer', m.selArgs({ kind: 'glow', amount: 1 }));
          select(m, range('A', 5, 12));
        }}
        notes={[
          'check: the change strip (Color, Transparency, Glow, Material) is a full-width Segmented with no caption, since the section names it; Color shows swatches (eight colors, three themes, the picked one ringed) under a caption; the others show their params form with units',
          "check: Apply adds a layer (representation.add-layer) with the selection target; the layers list under the form shows swatch, where, value and Remove; Clear all is the footer's quiet action",
          'check: the canvas draws the layers: color, transparency, glow; the section header says how many are applied',
          'question: layers are keyed by where (an address) and kind; does a second color on the same atoms replace the first or stack (the mock stacks, the last wins)?',
          "gap: ViewRow has no swatch slot; the layer's swatch is a data-colored span in the icon slot",
        ]}
      />
    )),
};

/** Measure and label: the points picked, the kinds enabled by count. */
export const MeasureFlow: StoryObj = {
  render: () =>
    mock(() => (
      <Play
        setup={(m) => {
          select(m, ['A:6', 'A:14']);
          m.openSection('measure');
          m.run('measurement.add', m.selArgs({ kind: 'distance' }));
        }}
        notes={[
          'check: the section lists the points from the selection (1, 2, ...) and a Segmented of Distance, Angle, Dihedral, Label with the ones the count does not fit disabled, their reason in the tooltip',
          'check: Add runs measurement.add; with 2 residues Distance is picked and Add ready; with 3 Angle; select one residue: Label, the footer says "A distance needs 2 points, 1 picked" if Distance is chosen',
          'check: the measurements made list below with Remove; the section header counts them',
          "check: a section's run that fails is posted to the stage's status line, bottom left, with its hint muted and Retry, staying until its ✕ (visual-language.md B9: a command's failure goes to the status line, never a line in the section); a name left empty (Component) is a check on what is typed and stays in the section. Each footer disables its action with the reason (the count, the structures) before anything runs, so from the panel a failure is rare: the status line is where one lands (the commands strip shows the `failed` or `blocked` result).",
          "gap: no section run in this fake fails once its footer allows it, so the status line's error is not reachable from the panel here; the History mock shows the same error line with Retry.",
          'question: a selection of residues gives points in the order they were clicked; a range selection gives its first four, which is not what a measurement means: should Measure take atoms picked by the Measure tool instead?',
        ]}
      />
    )),
};

/** Superpose: two structures contribute, a third has nothing selected. */
export const Superpose: StoryObj = {
  render: () =>
    mock(() => (
      <Play
        setup={(m) => {
          m.extraStructures = 2;
          m.noContribution = new Set(['4HHB']);
          select(m, range('A', 5, 12));
          m.openSection('superpose');
        }}
        notes={[
          'check: each structure is a row with its contribution or the reason it gives none ("nothing selected in it"); the footer says "Needs 2 structures with a selection, 1 has one" and Superpose is disabled until two contribute',
          'check: with one structure (the other stories) the section says it needs two',
          'gap: Superpose lists at most five structures and has no per-structure pick of the reference',
        ]}
      />
    )),
};

/** Many layers: the list scrolls with the section, the wells keep their places. */
export const ManyLayers: StoryObj = {
  render: () =>
    mock(() => (
      <Play
        setup={(m) => {
          for (let i = 0; i < 9; i++) {
            select(m, range(i % 2 ? 'A' : 'B', 1 + i, 4 + i));
            m.run(
              'representation.add-layer',
              m.selArgs({ kind: 'color', color: ['#e15759', '#59a14f', '#4e79a7'][i % 3] }),
            );
          }
          select(m, range('A', 5, 12));
        }}
        notes={[
          'check: nine layers list in the open Color section; the panel scrolls as one, the section headers stay where they were when one opens',
          'check: Clear all (footer) removes them with one command',
        ]}
      />
    )),
};
