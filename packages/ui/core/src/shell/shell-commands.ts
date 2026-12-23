/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive } from '@molstar/core/reactive';
import type { FieldOption, SelectField } from '../commands/fields.js';
import type { CommandDefinition, CommandResult, CommandRunOptions } from '../commands/types.js';
import { findView, mainNode, placedViews, type Refusal } from './layout.js';
import { movePlaces, moveToPending, moveToReady, moveToZone } from './move-to.js';
import { keyOf, type ShellModel, viewIdOf } from './shell-model.js';
import { placementLabel, PlacementRows } from './placement-items.js';
import { refusalWords } from './shell-labels.js';
import { isLayerHome } from './shell-types.js';

const select = (defaultValue: string, options: readonly FieldOption[]): SelectField => ({
  kind: 'select',
  defaultValue,
  options,
});

/** The part a command is of. */
const PartOf: Readonly<Record<string, string | undefined>> = {
  'view.back': 'layers',
  'view.toggle-rail': 'rail',
  'view.move': 'dragging',
  'view.place': 'placements',
};

/**
 * The shell's own commands (shell §3.9, headless §0.1): what its controls do, so the command menu, a key and an agent
 * do the same. An app registers them with its command manager (`manager.register(shellCommands(shell))` or its own
 * equivalent), in its category.
 */
export function shellCommands<Ctx = unknown>(
  shell: ShellModel,
  category = shell.labels.commandCategory,
): CommandDefinition<Ctx>[] {
  // The shell's words (shell §6): the app's, merged in the model.
  const t = shell.labels;
  // Several panes in the main area, or the active one in a window (a detached stage maximizes over the main area).
  const panes = () =>
    mainNode(shell.layout.value).root || findView(shell.layout.value, shell.activePane.value)?.window
      ? true
      : t.onePane;
  // Who runs a command (docking L1, Whose moves the locks govern): the person when the run says so (the command
  // manager's menu, palette and keys pass `origin: 'person'`), else the app (no origin: its own call).
  const by = (options: CommandRunOptions | undefined): 'person' | 'app' =>
    options?.origin === 'person' ? 'person' : 'app';
  const maximized = derive(shell.maximized, (m) => !!m);
  // The layout commands (docking L1, Locks): the person's run is refused while the layout is locked; the app's runs.
  const lockedFor = (options: CommandRunOptions | undefined) => by(options) === 'person' && shell.locked.value;
  // What a refused layout operation says (a refusal's reason in the shell's words), and that nothing changed.
  const refused = (r: Refusal, title: string, nothing: string): CommandResult => ({
    message: refusalWords(t, r, title) ?? nothing,
    changed: false,
  });
  const titleOf = (ref: string) => shell.view(ref)?.title ?? ref;
  const viewOption = (ref: string) => ({ value: ref, label: titleOf(ref) });
  // Where a view's field starts: the active pane when it is one of them, else the first.
  const activeOf = (views: readonly { value: string }[]) =>
    (views.find((v) => v.value === shell.activePane.value) ?? views[0])?.value ?? '';
  // The view a reset-location run is about: the argument, else the active pane.
  const refOf = (args: Readonly<Record<string, unknown>>) => String(args.ref || shell.activePane.value);
  const layoutRows = () => shell.layouts.map((l) => ({ value: l.id, label: l.label }));
  // The views a placement is for: registered, not a layer's (a card, a page, a modal), single.
  const placeable = () =>
    [...shell.views.value.values()]
      .filter((d) => !isLayerHome(d.home) && (d.instances ?? 'single') === 'single')
      .map((d) => d.id);
  const rowOf = (args: Readonly<Record<string, unknown>>) => PlacementRows.find((r) => r.id === args.placement);
  const commands: CommandDefinition<Ctx>[] = [
    {
      // Back in a card (shell §3.6): a command, so a host binds its key through the keymap (none by default).
      id: 'view.back',
      title: t.backTitle,
      category,
      icon: 'chevron-left',
      effect: 'view',
      when: () => (shell.backTarget(shell.card.value) ? true : t.noBack),
      run: () => {
        shell.back();
        return {};
      },
    },
    {
      id: 'view.expand',
      title: t.expandTitle,
      category,
      icon: 'maximize-2',
      alias: ['expand', 'focus mode'],
      on: () => shell.expanded,
      run: () => {
        shell.toggleExpanded();
        return { message: shell.expanded.value ? t.expandedMessage : t.notExpandedMessage };
      },
    },
    {
      id: 'view.fullscreen',
      title: t.fullscreenTitle,
      category,
      icon: 'fullscreen',
      alias: ['full screen'],
      when: () => shell.fullscreenAvailable.value,
      whenChanged: shell.fullscreenAvailable,
      on: () => shell.fullscreen,
      run: () => {
        shell.requestFullscreen();
        return {};
      },
    },
    {
      id: 'view.toggle-rail',
      title: t.toggleRailTitle,
      category,
      icon: 'chevrons-right',
      on: () => shell.railShown,
      run: (_args, _ctx, _signal, options) => {
        shell.toggleRail(undefined, { by: by(options), under: 'app' });
        return { message: shell.railShown.value ? t.viewsShownMessage : t.viewsHiddenMessage };
      },
    },
    {
      id: 'view.maximize-pane',
      title: t.maximizePaneTitle,
      category,
      icon: 'maximize',
      alias: ['maximize', 'zoom pane'],
      // Only with several panes (shell §2.1), or the active pane in a window.
      when: panes,
      on: () => maximized,
      run: (_args, _ctx, _signal, options) => {
        shell.toggleMaximize(shell.activePane.value, { by: by(options) });
        return { message: shell.maximized.value ? t.maximizedMessage : t.allPanesMessage };
      },
    },
    {
      id: 'view.grid-panes',
      title: t.gridTitle,
      category,
      icon: 'layout-grid',
      alias: ['grid', 'tile panes'],
      when: () => (mainNode(shell.layout.value).root ? true : t.onePane),
      run: (_args, _ctx, _signal, options) => {
        if (lockedFor(options)) return { message: t.layoutLocked, changed: false };
        shell.arrangeGrid(undefined, { by: by(options) });
        return { message: t.gridMessage };
      },
    },
    {
      id: 'view.close-pane',
      title: t.closePaneTitle,
      category,
      icon: 'x',
      // The app's content is no pane to close; a view beside it is.
      when: () =>
        shell.activePane.value !== 'content' && shell.paneNode(shell.activePane.value) ? true : t.nothingToClose,
      run: (_args, _ctx, _signal, options) => {
        // The active pane falls back to the content as its ref leaves (shell §2.1).
        const ref = shell.activePane.value;
        const no = shell.close(ref, { by: by(options) });
        return no ? refused(no, titleOf(ref), '') : { message: t.paneClosedMessage };
      },
    },
    {
      // a view shown by its ref (shell §3.2, Put back): a hidden one back where it was, a folded one unfolded
      id: 'view.show',
      title: t.showViewTitle,
      category,
      icon: 'eye',
      alias: ['put back', 'show view'],
      params: () => {
        const refs = [...new Set([...shell.layout.value.hidden, ...shell.views.value.keys()])].filter((r) =>
          shell.view(r),
        );
        return {
          ref: select(
            refs[0] ?? '',
            refs.map((r) => ({ value: r, label: shell.view(r)!.title })),
          ),
        };
      },
      run: (args, _ctx, _signal, options) => {
        const ref = typeof args.ref === 'string' ? args.ref : '';
        if (!shell.view(ref)) return { message: t.noSuchView, changed: false };
        shell.show(viewIdOf(ref), { key: keyOf(ref), by: by(options) });
        return {};
      },
    },
    {
      // the person's last layout step back (docking L2, Undo): a drop in the wrong place is one key back
      id: 'view.undo-layout',
      title: t.undoLayout,
      category,
      icon: 'undo-2',
      alias: ['undo layout', 'undo move'],
      shortcut: { key: 'z', mod: true, alt: true },
      when: () => (shell.locked.value ? t.layoutLocked : shell.canUndoLayout.value ? true : t.nothingToUndo),
      run: (_args, _ctx, _signal, options) =>
        shell.undoLayout({ by: by(options) })
          ? { message: t.layoutUndoneMessage }
          : { message: t.nothingToUndo, changed: false },
    },
    {
      id: 'view.reset-layout',
      title: t.resetLayoutTitle,
      category,
      icon: 'list-restart',
      // undoable (shell §2, Persistence): the status offers Undo
      run: (_args, _ctx, _signal, options) => {
        const r = shell.resetLayout({ by: by(options) });
        return r ? refused(r, '', t.layoutUnchanged) : { message: t.layoutResetMessage, undoable: true, changed: true };
      },
    },
    {
      id: 'view.reset-location',
      title: t.resetLocationTitle,
      category,
      icon: 'list-restart',
      when: () => (shell.locked.value ? t.layoutLocked : true),
      params: () => {
        const views = placedViews(shell.layout.value).map(viewOption);
        return { ref: select(activeOf(views), views) };
      },
      run: (args, _ctx, _signal, options) => {
        const ref = refOf(args);
        if (!shell.view(ref)) return { message: t.noSuchView, changed: false };
        const r = shell.resetLocation(ref, { by: by(options) });
        return r
          ? refused(r, titleOf(ref), t.atHome(titleOf(ref)))
          : { message: t.locationResetMessage(titleOf(ref)), undoable: true, changed: true };
      },
    },
    {
      // a view to a place, in the words Move to lists (docking L5): a row a place in the palette for the active pane
      id: 'view.move',
      title: t.moveViewTitle,
      category,
      icon: 'move-3d',
      alias: ['move view', 'move to', 'dock'],
      when: () => (shell.locked.value ? t.layoutLocked : true),
      params: () => {
        const views = placedViews(shell.layout.value)
          .filter((r) => shell.mayMove(r))
          .map(viewOption);
        return {
          ref: select(activeOf(views), views),
          to: { kind: 'text', defaultValue: '' },
        };
      },
      // the places come from the drag's chunk (loaded on first use): the list is made again when it arrives
      presetsChanged: moveToReady(shell),
      presets: () => {
        const ref = shell.activePane.value;
        void moveToPending(shell);
        return movePlaces(shell, ref).map((p) => ({ id: p.id, title: p.label, values: { ref, to: p.label } }));
      },
      run: (args, _ctx, _signal, options) => {
        // the places are read by the drag's chunk (loaded on first use): a command before it arrived waits for it
        const pending = moveToPending(shell);
        const go = () => {
          if (lockedFor(options)) return { message: t.layoutLocked, changed: false };
          const ref = refOf(args);
          if (!shell.view(ref)) return { message: t.noSuchView, changed: false };
          const to = String(args.to ?? '').toLowerCase();
          const place = movePlaces(shell, ref, by(options)).find(
            (p) => p.id.toLowerCase() === to || p.label.toLowerCase() === to,
          );
          if (!place) return { message: t.noSuchPlace, changed: false };
          // the message is the command's: the manager reports it
          const refusal = moveToZone(shell, ref, place.zone, by(options), false);
          return refusal
            ? { message: refusal, changed: false }
            : { message: t.moved(titleOf(ref), place.label), undoable: true, changed: true };
        };
        return pending ? pending.then(go) : go();
      },
    },
    {
      // a view placed on the stage (shell §2.1, Placements): a row a placement and side for each view, a refused one
      // saying why (its reason the row's description, and the run blocked with it)
      id: 'view.place',
      title: t.placeViewTitle,
      category,
      icon: 'panel-right',
      alias: ['place view', 'beside', 'over the content', 'replace the content'],
      params: () => {
        const views = placeable().map(viewOption);
        const rows = PlacementRows.map((r) => ({ value: r.id, label: placementLabel(shell, r) }));
        return { ref: select(activeOf(views), views), placement: select('beside-right', rows) };
      },
      presets: () =>
        placeable().flatMap((ref) =>
          PlacementRows.map((r) => ({
            id: `${ref}:${r.id}`,
            title: `${titleOf(ref)}: ${placementLabel(shell, r)}`,
            values: { ref, placement: r.id },
            description: shell.placements.refusal(ref, r.placement, r.side),
          })),
        ),
      check: (args) => {
        const row = rowOf(args);
        return row ? shell.placements.refusal(String(args.ref ?? ''), row.placement, row.side) : t.noSuchPlace;
      },
      run: (args, _ctx, _signal, options) => {
        const ref = String(args.ref ?? '');
        const row = rowOf(args);
        if (!shell.view(ref)) return { message: t.noSuchView, changed: false };
        if (!row) return { message: t.noSuchPlace, changed: false };
        const r = shell.place(ref, row.placement, row.side, { by: by(options) });
        if (!r.ok) return { message: r.reason, changed: false };
        const where = placementLabel(shell, row);
        return r.changed
          ? { message: t.placedMessage(titleOf(ref), where), undoable: true, changed: true }
          : { message: t.layoutUnchanged, changed: false };
      },
    },
    {
      // one row a layout in the palette (its label), each applying that layout
      id: 'view.layouts',
      title: t.layoutsTitle,
      category,
      icon: 'layout-grid',
      when: () => (shell.locked.value ? t.layoutLocked : shell.layouts.length ? true : t.noSuchLayout),
      params: () => ({ id: select(shell.layouts[0]?.id ?? '', layoutRows()) }),
      presets: () => shell.layouts.map((l) => ({ id: l.id, title: l.label, values: { id: l.id } })),
      run: (args, _ctx, _signal, options) => {
        const id = String(args.id ?? '');
        const label = shell.layouts.find((l) => l.id === id)?.label ?? id;
        const r = shell.applyLayout(id, { by: by(options) });
        if (!r) return { message: t.layoutAppliedMessage(label), undoable: true, changed: true };
        return r.refused === 'nowhere'
          ? { message: t.noSuchLayout, changed: false }
          : refused(r, label, t.layoutUnchanged);
      },
    },
  ];
  // what the shell is without has no command (shell §2.2)
  return commands.filter((c) => !PartOf[c.id] || shell.hasPart(PartOf[c.id]!));
}
