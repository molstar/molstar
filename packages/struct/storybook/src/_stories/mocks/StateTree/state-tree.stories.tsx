/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Design mock: State tree (views.md, State tree; features.md F-TREE-1, F-TREE-2; scene-model.md; session.md, the
// engine's tree is the truth for `data` (A1); ux-principles.md §11, the expert panel's words). Crude on purpose: the
// page, the cell form and Update are on the real plugin (1CBS from the fixtures); the failed cell and the long tree
// are fake cells (no engine), deleted when the built view lands.

import { State } from '@molstar/core/reactive';
import { onCleanup, Show } from '@molstar/ui/dom';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { DesignNotes, MockFrame, mock, ReferenceBanner } from '../../support/mock-frame.js';
import { createRealPlugin, type RealPlugin } from '../../support/real-plugin.js';
import { RealRanStrip } from '../../support/real-stage.js';
import { type Cell, entryCells, failedEntry, longTree, StateTreeCtx } from './model.js';
import { MockControls, StateTreePage } from './page.js';

const meta: Meta = { title: 'Viewer/Design/Mocks/State tree', parameters: { layout: 'fullscreen' } };
export default meta;
type Story = StoryObj;

function story(
  cells: Cell[],
  options: { picked?: string; open?: string[]; networkUp?: boolean },
  notes: readonly string[],
) {
  return mock(() => {
    const ctx = new StateTreeCtx(cells, options);
    if (options.networkUp) ctx.networkUp.set(true);
    onCleanup(() => ctx.dispose());
    return (
      <MockFrame plugin={ctx.plugin} height="720px" notes={[...notes, ...common]}>
        <div style="flex: 1; min-width: 0; display: grid; grid-template-rows: 1fr auto; background: var(--msui-surface-sunken);">
          <div style="display: flex; min-height: 0;">
            <StateTreePage ctx={ctx} />
          </div>
          <MockControls ctx={ctx} />
        </div>
      </MockFrame>
    );
  });
}

/**
 * The page on the real plugin: 1CBS loaded from the fixtures, the tree `plugin.models.stateTree`, every action a
 * `state.*` or `history.*` run of the plugin (the commands strip is the plugin's). `pick` is the transformer of the cell
 * picked at the start.
 */
function realStory(options: { pick?: string }, notes: readonly string[]) {
  return mock(() => {
    const made = new State<{ real: RealPlugin; ctx: StateTreeCtx } | undefined>(undefined);
    let gone = false;
    let real: RealPlugin | undefined;
    let ctx: StateTreeCtx | undefined;
    onCleanup(() => {
      gone = true;
      ctx?.dispose();
      void real?.dispose();
    });
    void (async () => {
      const r = await createRealPlugin();
      if (gone) return void r.dispose();
      real = r;
      await r.loadFixture('1cbs_full.bcif');
      await r.plugin.settle();
      const nodes = r.plugin.models.stateTree.nodes;
      const picked = options.pick ? nodes.find((n) => n.transformer === options.pick)?.ref : undefined;
      ctx = new StateTreeCtx([], { real: r, open: nodes.filter((n) => n.children.length).map((n) => n.ref), picked });
      if (!gone) made.set({ real: r, ctx });
    })();
    return (
      <div style="display: grid; align-content: start;">
        <ReferenceBanner />
        <div style="height: 720px; display: flex; overflow: hidden; border-bottom: 1px solid var(--msui-line);">
          <Show when={made} fallback={() => <span style="padding: var(--msui-space-3);">Loading 1CBS…</span>}>
            {({ ctx: c }) => (
              <div style="flex: 1; min-width: 0; display: grid; grid-template-rows: 1fr auto; background: var(--msui-surface-sunken);">
                <div style="display: flex; min-height: 0;">
                  <StateTreePage ctx={c} />
                </div>
                <MockControls ctx={c} />
              </div>
            )}
          </Show>
        </div>
        <Show when={made}>{({ real: r }) => <RealRanStrip real={r} />}</Show>
        <DesignNotes notes={[...realNotes, ...notes, ...common]} />
      </div>
    );
  });
}

const realNotes = [
  "check: this page is on the real plugin: 1CBS is loaded from the fixture set, the rows are `plugin.models.stateTree` (the engine's own cells, a parse as a dimmed ghost), a pick runs `state.get`, the eye `state.set-visibility`, Update `state.update`, Remove `state.remove`, Undo and Redo `history.undo` and `history.redo`, in the plugin's commands strip.",
  "gap: the real tree has no anvil cells, no locked cell and no row descriptions (`StateNode` has none); the form is the cell's flat params (text, numbers, switches, an asset's url): `state.get` gives values, never the transformer's definition, so a nested one (a representation's type and themes) has no field. The anvil, Long tree and Failed cell stories stay on the fake plugin (a failed cell cannot be made: the plugin puts a failed apply or update back).",
  'gap: "Change it elsewhere" and "Network up" are not here: the plugin has no outside edit to run, and a cell it could not build is rolled back, not kept failed.',
];

const common = [
  'gap: the fake plugin has no state-tree model: the cells, a cell as a state, the undo stack and the `state.*` and `history.*` commands are stand-ins in the mock folder; models.* would need a read-only cells model for a host or a headless test.',
  'gap: the row has one icon slot, so a row with children shows the chevron and not the kind icon (as the Scene mock); the row\'s muted description is what the engine\'s object says of itself ("1 model", "1,186 elements"; none for most), never the transformer\'s name: that is the cell\'s Details.',
  'gap: ParamsForm cannot disable a form (a locked cell\'s parameters): the mock disables Update and says "locked" under Details.',
  "question: commands.md has no Retry for a failed cell. The mock registers it as the cell's applicable action `state.run-action { action: 'retry' }`; or is Retry a forced `state.update` with the same params?",
  'question: F-HIST-1 says a failed run restores its checkpoint, but a cell the engine could not build stays in the tree, failed (a download that 404s). The mock keeps a load-time failure as a failed cell, and refuses a failed Update as a `failed` result (the cell keeps its values, no undo step, the reason in the status line).',
  "question: the page's open and closed rows are view state here; the engine has `cell:collapsed` (session.md), saved with the session. Which one does the page follow?",
  'gap: the drafts name no narrowest width for the page; the cell stays a column on the right of the tree at every width (240 px to 360 px, the tree takes the rest), so below about 560 px the tree is cut very narrow. What the page does there (a sheet over the tree, the page closed to the compact layout) is not drafted.',
  'question: the toolbar has a search (the Scene tree has one; EC-205 wants a long list virtual). F-TREE-1 names no search, and F-TREE-2 (selectors) is not drawn: is the search a plain filter on label, transformer and ref, or the selector language?',
];

export const ThePage: Story = {
  name: 'The page',
  render: () =>
    realStory({}, [
      'check: the expert page, the full main area: the engine\'s cells as a tree (rows: the kind icon or the chevron, the label, the transformer\'s name muted, the eye, "…") beside the picked cell. Nothing is picked: "Pick a cell to see its parameters." Pick a row (runs state.get; the commands strip shows it).',
      "check: the words are the engine's (cell, transformer, ref, Download, Parse CIF, ...): ux-principles.md §11 allows them here only; the default rail has no State tree (`viewerSpec.stateTree.onRail` off).",
      'check: "Membrane orientation" and "Membrane planes" are cells an extension made (transformer `anvil:membrane-orientation`: its namespace is its owner\'s); pick one: Details says "Made by ANVIL (an extension)". "Focus surroundings" is a ghost, locked cell the engine made itself: dimmed; Remove in its menu is greyed with the reason.',
      'check: the eye hides a cell (state.set-visibility, one undo step: the Undo control below); the "…" menu holds what can be added under the cell (state.apply: Add Parse CIF, ...), Retry when it failed, and Remove (state.remove, with what is below it). A finished one is a toast bottom left; Undo undoes it (history.undo).',
      'check: the search keeps the matching cells and the cells above them, all open; clear it and the tree is as it was.',
      'question: the draft says an expert page, not what it opens at (the picked cell, the first cell, nothing). The mock opens at nothing picked.',
    ]),
};

export const CellForm: Story = {
  name: "A cell's form",
  render: () =>
    realStory({ pick: 'ms-plugin.structure-representation-3d' }, [
      'check: the picked row is the selected state; beside it the cell: its label and kind with the eye and "…", then Parameters (the transformer\'s own params as a ParamsForm, open) and Details (closed). The form is the engine\'s: Type is a choice with its params (Ball & Stick: size factor, ignore hydrogens), Color theme, Size theme, Alpha.',
      'check: edit a field: nothing is committed (no command in the strip); the well\'s meta and the footer say "1 changed", Reset puts the cell\'s values back. The form is a draft, so a person sees what one Update will do before it is a step.',
      'check: pick a cell with no parameters (CIF File): "No parameters", no Update. Pick the Download: Url and Binary. Pick the ANVIL cell: its own params through the same generic form (no editor claims them).',
      'gap: params that no editor claims are drawn by the generic ParamsForm for every transformer; the draft says nothing about a transformer with a custom editor here (a transfer function, an annotation): shown as its raw params.',
      'question: a draft with Update, or each change at once (as the Scene inspector)? F-TREE-1 says "forms that refresh when the node changes elsewhere, except while edited", which asks for a draft; the mock draws a draft so one Update is one undo step however many fields changed.',
    ]),
};

export const Update: Story = {
  render: () =>
    realStory({ pick: 'ms-plugin.download' }, [
      'check: on the real plugin the Download is picked (its flat params are the form: Url and Binary; a representation\'s are nested): set Url to "not a url" and Update: the plugin refuses (`failed`, put back, no undo step), the reason is on the status line with Retry; flip Binary and Update: one `state.update`, one undo step. The check below was drawn for Cartoon:',
      'check: Cartoon is picked. Set Alpha to 0.5 and Color theme to Element symbol, then Update: one command (state.update with the two changed params), the cell and what is built from it show the updating mark for a moment, a toast says "Updated Cartoon", the footer is back to nothing changed. Undo (Mock controls) undoes both fields as one step: the form follows the cell back.',
      'check: pick the Download, set Url to "not a url" and Update: refused (`failed`, class and message in the strip), the draft stays and the form does not move; the reason is posted to the stage\'s status line, bottom left, its hint muted after it, with Retry and Show, staying until its ✕ (visual-language.md B9: a command\'s failure goes to the status line, never under the form), and there is no undo step. Fix the Url (https://...) and Update (or Retry after fixing: Retry runs the same update again, so it fails again until then).',
      'check: edit a field, then press "Change it elsewhere" (the engine changes the cartoon\'s Alpha by itself): the draft stays, the footer adds "the cell changed elsewhere"; Reset takes the engine\'s values. With nothing edited, the form simply follows.',
      'check: a change made outside a command is not an undo step: Undo does not offer it (F-HIST-5: History says earlier steps may be unsafe).',
      'gap: a slider drag would coalesce into one step at release; here Update is the one step, so no coalesce key is needed on `state.update`.',
      'gap: `state.update` takes the changed top-level params; commands.md wants the changed path (a nested group in a mapped choice is sent whole).',
    ]),
};

export const FailedCell: Story = {
  name: 'Failed cell',
  render: () =>
    story(
      [...entryCells('1CBS'), ...failedEntry()],
      {
        picked: 'af-dl',
        open: ['1cbs-dl', '1cbs-cif', '1cbs-traj', '1cbs-model', '1cbs-struct'],
      },
      [
        'check: the second download failed: its row has the failed mark and a "Failed" tooltip, no chevron (nothing was built under it); the cell shows the error in its column with what to do, and Retry beside it (state.run-action retry): a failed cell is the tree\'s lasting state, so it stays in place (B9). Its message is also posted once, as it happens (here as the story opens), to the status line with Retry and Show (Show picks the cell). The form below is its own: fix the Url and Update (a failed cell can be updated too).',
        'check: Retry while the network is down (Mock controls: Network up is off) fails again: the same error, "(attempt 2)" appended in the cell\'s column, and the failed run is posted to the status line (Retry, Show); the strip shows the `failed` result; nothing moves. Turn Network up on and Retry: the cell is updating, then ready, and a toast says it loaded. The row\'s menu has Retry too.',
        'check: Remove from the "…" menu removes the failed cell (one undo step; a toast); Undo brings it back failed.',
        "question: a failed cell has no row of its own in the tree for the error; the mark and the cell's column carry it. Should the tree show a count of failed cells (an expert looking for what broke in a long tree)?",
        'question: is a retry an undo step? The mock says no (it is a run of the same cell, not a change).',
      ],
    ),
};

export const LongTree: Story = {
  name: 'Long tree',
  render: () =>
    story(
      longTree(120),
      { picked: '1cbs-struct', open: ['1cbs-dl', '1cbs-cif', '1cbs-traj', '1cbs-model', '1cbs-struct'] },
      [
        'check: 1,080 cells (120 entries), every entry closed but the first: the tree is virtual (EC-205): scroll it, only a screenful is in the DOM; opening an entry grows its rows in place. Type "anvil" in the search: the matching cells and the ones above them, all open; clear it.',
        "check: the count beside the search follows what is loaded; Remove on an entry's Download removes everything below it (the toast says how many), one undo step.",
        "gap: Home/End and type-ahead in the tree are not drawn (the mock has Enter, Space, Left and Right on a row); `@molstar/ui`'s TreeNavigation is the right piece, left for the built view.",
      ],
    ),
};
