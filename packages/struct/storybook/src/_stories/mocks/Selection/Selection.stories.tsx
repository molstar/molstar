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
import { mock, MockFrame } from '../../support/mock-frame.js';
import { isMac, residues, SelectionMock } from './selection-mock.js';
import { SelectionPanel, SelectionStage } from './selection-views.js';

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

/** Nothing selected: no bar, the panel says how to start; a click on empty canvas clears nothing and says nothing. */
export const Empty: StoryObj = {
  render: () =>
    mock(() => (
      <Play
        notes={[
          'check: no selection bar while nothing is selected (chrome appears with what it acts on)',
          'check: the panel says how to select ("Turn on Select and click, or type a target")',
          'check: a click on empty canvas with nothing selected runs selection.clear (unchanged) and shows no Restore',
          'check: Escape with nothing selected does nothing and never resets the camera',
          'gap: models.selection lacks mode and granularity (the draft puts granularity on the model); the mock keeps both beside the fake and sets them through selection.set-mode and selection.set-granularity',
          'gap: models.hover is set by the pick bridge, not by a command; a hover.set per pointer move would fill the commands strip, so the mock keeps the hover label local',
        ]}
      />
    )),
};

/** Eight residues selected: the bar with its summary, Color, Show as, Hide, Clear. */
export const Selected: StoryObj = {
  render: () =>
    mock(() => (
      <Play
        setup={(m) => select(m, range('A', 5, 12))}
        notes={[
          'check: the bar shows the summary in Mol* words ("8 residues") as a menu button, then Color, Show as, Hide, Clear',
          'check: Color opens swatches and "Color by…"; Show as opens the type strip; each runs one command on the selection target',
          'check: Hide dims the residues and runs representation.hide; Unfocus appears in the bar while focused (double-click a residue)',
          'check: the panel lists the structure line, Focus and Clear, and the history fills as the selection is replaced',
          'question: representation.hide (views.md, the bar) and representation.set-visibility (ux-principles.md, the matrix) name the same action; the mock uses representation.hide',
          'question: do representation.color, .set and .hide take { target } for a selection? The fake plugin takes a scene node; the mock overrides them with the target form',
          'question: "Make a component", "Measure" and "Clip…" in the summary menu run component.add, measurement.start and clipping.add stand-ins; commands.md has no ids for the second and third',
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
          'check: the bar is replaced by "Selection cleared · Restore" for restoreToastMs (8 s, a line runs down under it)',
          'check: Restore runs selection.previous and brings the newest earlier selection (B:2-6, "5 residues"); Restore again is in the panel list',
          'check: after the toast ends the history still has the entries (Previous selections in the panel)',
          'check: Shift+click and Cmd/Ctrl+click replace nothing; a plain click replaces the selection and pushes the old one onto the history',
          'check: a drag (rotate) never clears: press on empty canvas and drag past the slop; a gesture line says so',
          'gap: selection.previous restores only the newest entry; the panel list restores an older one through a selection.restore stand-in (index), which the commands draft lacks',
          'question: the toast replaces the bar; if the bar was open on Show as, its tray is lost with it (nothing is selected, so nothing to act on): acceptable?',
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
          <div style="width: 300px; flex: none; overflow: auto; padding: var(--msui-space-3); border-left: 1px solid var(--msui-line); background: var(--msui-surface); display: grid; gap: var(--msui-space-3); align-content: start;">
            <Segmented<number>
              label="Click slop (px)"
              size="sm"
              options={[
                { value: 4, label: '4' },
                { value: 10, label: '10' },
                { value: 24, label: '24' },
              ]}
              value={m.slopPx}
            />
            <table style="border-collapse: collapse; font-size: var(--msui-text-xs);">
              <thead>
                <tr style="text-align: left; color: var(--msui-text-muted);">
                  <th>Gesture</th>
                  <th>Select</th>
                  <th>Interact</th>
                </tr>
              </thead>
              <tbody>
                {[
                  ['click', 'selection.set', 'focus.set'],
                  ['Shift+click', 'selection.extend', 'selection.extend'],
                  [`${mod}+click`, 'selection.toggle', 'selection.toggle'],
                  ['double-click', 'focus.set', 'focus.set'],
                  ['right-click', 'atom menu', 'atom menu'],
                  ['click, empty', 'selection.clear', 'nothing'],
                  ['drag past slop', 'rotate only', 'rotate only'],
                  ['Escape', 'selection.clear', 'selection.clear'],
                ].map(([g, a, b]) => (
                  <tr style="border-top: 1px solid var(--msui-line);">
                    <td style="padding: 2px 4px 2px 0;">{g}</td>
                    <td>{a}</td>
                    <td>{b}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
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
          'check: Save stores the selection as an address list (the row shows "A:1-3,B:4-9" style text, author numbering); saving needs a selection and a name (blocked and invalid are typed results, never a throw)',
          'check: Apply replaces the selection (selection.apply-named, which the history keeps); Remove forgets the named one',
          'check: with nothing selected Save is disabled and says why in its tooltip',
          'question: named selections are "saved, an undo step" (selection.md) but the Selection panel draft does not place them; the mock puts them below the history in the panel; or should they live in the target field and the Select group only?',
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
          'check: the history is bounded (config.selection.historySize, 10): twelve replaced selections leave ten entries',
          'check: a long history scrolls inside the panel',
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
          "question: below viewerSpec.layout.compactBelowPx does the mode strip fold into the toolbar's Tools menu (views.md), or stay as two segmented pickers as here?",
        ]}
      />
    )),
};
