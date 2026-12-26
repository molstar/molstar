/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The viewer's own actions on a Scene row (viewer › Scene › Tree › Actions), in a menu's order: each runs its command
// as the person's, by ref (EC-33). `common` puts it in the inspector's bar; Remove never is.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import type { OwnAction } from '@molstar/ui/components/action/action';
import type { MenuItem } from '@molstar/ui/components/context-menu/context-menu';
import type { IconRef } from '@molstar/ui/components/icon/icon';
import type { Ref } from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';
import { measurementWanted, pointsTarget, readMeasurements } from '../selection/measure-points.js';
import { sequenceMenu } from '../sequence/sequence-menu.js';
import { representationLegendShown, showRepresentationLegend } from '../looks/theme-help.js';
import { clipboardCopy } from '../selection/viewer-menus.js';
import { holdsSelection } from '../selection/in-selection.js';
import { leadsTo, opensCommands } from '../leads.js';
import type { RowAction, RowActionPart, RowKind, RowsOn } from './row-actions.js';
import { focusWords } from './scene-focus.js';
import { isEntitiesRow } from './scene-labels.js';

const EntityKinds: readonly RowKind[] = ['entity', 'chain', 'residue'];
/** The kinds a part of is picked on the canvas. */
const PartKinds: readonly RowKind[] = ['volume', 'particles', 'shape'];
const SelectionView = 'core.tab.selection';

const row = (on: RowsOn) => on.rows[0];
const has = (on: RowsOn, ...ids: string[]) => ids.every((id) => on.plugin.commands.get(id) !== undefined);
const run = (on: RowsOn, id: string, args: () => object) => () => void on.run(id, args());
const node = (on: RowsOn) => {
  const id = row(on).id;
  return id === undefined ? undefined : (on.tree?.node(id).value ?? on.plugin.models.scene.get(id));
};
/** The atoms a row stands for (`@<node>`): a representation's are its component's. */
const target = (on: RowsOn) => {
  const r = row(on);
  return `@${r.kind === 'representation' ? (node(on)?.parent ?? r.id) : r.id}`;
};
const nothingSelected = (on: RowsOn) =>
  derive(on.plugin.models.selection.summary, (s) => (s.empty ? 'Nothing is selected' : undefined));

/** The part pointed at is selected. */
const isSelected = (on: RowsOn) => !!on.part && !!on.plugin.models.selection?.holdsPart(on.part);

/** The measurement of the row, read as its action runs. */
const measurement = async (on: RowsOn) => (await readMeasurements(on.plugin))?.find((m) => m.ref === row(on).id);

/** Clip this…: a plane through what the row draws (Front away), or a slab, active, shown in Selection's Clipping. */
async function clip(on: RowsOn, place?: 'slab') {
  const r = await on.run('clipping.add', { node: row(on).id, ...(place ? { place } : {}) });
  const cut = r.ok ? (r.value as { ref?: Ref } | undefined)?.ref : undefined;
  if (!cut) return;
  await on.run('tool.set', { tool: 'clip', args: { ref: cut } });
  await on.run('view.show-section', { view: SelectionView, section: 'clipping' });
}

/** Move…: the move tool on the row's model (its handles), shown in Selection's Move. */
async function move(on: RowsOn) {
  const r = await on.run('tool.set', { tool: 'move', args: { ref: row(on).id } });
  if (r.ok) await on.run('view.show-section', { view: SelectionView, section: 'move' });
}

/** What removes a row of each kind, and the argument it is named by. */
const Removes: Readonly<Record<RowKind, readonly [command: string, arg: string]>> = {
  structure: ['structure.remove', 'structure'],
  component: ['component.remove', 'ref'],
  representation: ['representation.remove', 'ref'],
  volume: ['volume.remove', 'ref'],
  'volume-representation': ['volume.remove', 'ref'],
  particles: ['particles.remove', 'ref'],
  'particles-representation': ['particles.remove', 'ref'],
  shape: ['shape.remove', 'ref'],
  measurement: ['measurement.remove', 'ref'],
};

const presetsOf = (on: RowsOn) =>
  on.plugin.models.presets?.catalog.value.filter((p) => p.kind === 'representation') ?? [];

/** The color themes that apply to a component's structure now. */
const themesOf = (on: RowsOn) => {
  const { themes, scene } = on.plugin.models;
  const structure = scene.structureOf(row(on).id!);
  return themes?.catalog.value.filter((t) => !structure || themes.appliesNow([structure], t.name) !== 'none') ?? [];
};

const Modify = [
  ['union', 'Include the selection', 'squares-unite'],
  ['subtract', 'Subtract the selection', 'squares-subtract'],
  ['intersect', 'Intersect with the selection', 'squares-intersect'],
] as const;

/** The Sequence row's own menu (viewer › Sequence), each of its rows a part. */
const SequenceItems = [
  'add-track',
  'style',
  'colors',
  'chains',
  'kinds',
  'follow',
  'legend',
  'numbers',
  'lens',
] as const;

const density = (on: RowsOn) => on.tree?.volumes.density;

/** The key of a node being removed: its row dims until it is gone. */
export const removedKey = (id: Ref) => `cell:${id}/removed`;

/** A switch as a button that says what a press does: its work and its failure the switch's, no state of its own. */
const switched = (eye: OwnAction | undefined, label: OwnAction['label'], icon: OwnAction['icon']): RowAction => ({
  ...(eye ?? { run: () => {} }),
  label,
  icon,
  on: undefined,
});

/** The table. */
export const SceneRowActions: readonly RowActionPart[] = [
  {
    id: 'core.node.preset',
    kinds: ['structure'],
    common: 1,
    applies: (on) =>
      on.plugin.models.presets ? derive(on.plugin.models.presets.catalog, () => presetsOf(on).length > 0) : false,
    action: (on) => ({
      label: 'Preset',
      icon: 'sparkles',
      items: () =>
        presetsOf(on).map(
          (p, i, all): MenuItem => ({
            id: `preset:${p.id}`,
            label: p.title,
            separated: i > 0 && p.group !== all[i - 1].group,
            run: run(on, 'structure.apply-preset', () => ({ target: target(on), preset: p.id })),
          }),
        ),
    }),
  },
  {
    id: 'core.focus.frame',
    kinds: ['focus'],
    common: 1,
    action: (on) => ({ label: 'Frame again', icon: 'scan', run: () => void on.tree?.focus?.frame() }),
  },
  {
    id: 'core.focus.keep',
    kinds: ['focus'],
    common: 2,
    able: (on) => has(on, 'focus.keep'),
    action: (on) => ({ label: 'Keep this view', icon: 'pin', run: run(on, 'focus.keep', () => ({})) }),
  },
  {
    id: 'core.focus.clear',
    kinds: ['focus'],
    common: 3,
    action: (on) => ({
      label: 'Clear focus',
      icon: 'locate-off',
      separated: true,
      run: run(on, 'focus.clear', () => ({})),
    }),
  },
  {
    // v5's Reset: the focus ended, the camera to the whole scene (not to where it was before the focus)
    id: 'core.focus.reset',
    kinds: ['focus'],
    able: (on) => on.plugin.commands.describe('camera.reset')?.available === true,
    action: (on) => ({
      label: 'Clear focus and reset camera',
      icon: 'rotate-ccw',
      run: () => void on.run('focus.clear', {}).then(() => on.run('camera.reset', {})),
    }),
  },
  {
    id: 'core.focus.again',
    kinds: ['focus:recent'],
    common: 1,
    action: (on) => ({ label: 'Focus again', icon: 'focus', run: () => void on.tree?.focus?.again(row(on).key) }),
  },
  {
    // always the row, whatever is selected (Focus the selection is its own)
    id: 'core.node.focus',
    kinds: ['structure', 'component', 'representation', ...EntityKinds, 'particles', 'measurement'],
    common: 2,
    able: (on) => {
      const { kind } = row(on);
      return has(on, kind === 'particles' ? 'particles.focus' : kind === 'measurement' ? 'camera.frame' : 'focus.set');
    },
    action: (on) => ({
      label: 'Focus',
      icon: 'focus',
      run: () => {
        const { kind, id } = row(on);
        if (kind === 'particles') return void on.run('particles.focus', { ref: id });
        if (kind === 'measurement')
          return void measurement(on).then((m) => m && on.run('camera.frame', { target: pointsTarget(m) }));
        const n = node(on);
        const focus = on.tree?.focus;
        // an Entities row focuses by its words (viewer › Scene › Focus)
        if (n && focus && isEntitiesRow(n.kind))
          return void focus.focus(target(on), focusWords(n, on.tree!.node(n.parent ?? '').value?.label));
        void on.run('focus.set', { target: target(on) });
      },
    }),
  },
  {
    id: 'core.node.focus-selection',
    kinds: ['structure', 'component'],
    able: (on) => has(on, 'focus.set'),
    applies: (on) => holdsSelection(on.plugin, { select: { node: row(on).id! } }),
    action: (on) => ({
      label: 'Focus the selection',
      icon: 'focus',
      run: run(on, 'focus.set', () => ({ target: 'selection' })),
    }),
  },
  {
    // v5's shift-click, while something is focused
    id: 'core.node.add-focus',
    kinds: EntityKinds,
    common: 7,
    able: (on) => has(on, 'focus.set'),
    applies: (on) => (on.plugin.models.focus ? derive(on.plugin.models.focus.current, (c) => !!c) : false),
    action: (on) => ({
      label: 'Add to the focus',
      icon: 'plus',
      run: run(on, 'focus.set', () => ({ target: target(on), add: true })),
    }),
  },
  {
    // on the canvas, where a row has its eye
    id: 'core.node.hide',
    kinds: PartKinds,
    able: (on) => has(on, 'scene.set-visibility'),
    applies: (on) => !!on.part,
    action: (on) => ({
      label: 'Hide',
      icon: 'eye-off',
      run: run(on, 'scene.set-visibility', () => ({ node: row(on).id, visible: false })),
    }),
  },
  {
    id: 'core.node.select',
    kinds: ['structure', 'component', 'representation', ...EntityKinds, ...PartKinds],
    common: 3,
    able: (on) => has(on, 'selection.set'),
    // of a volume, a shape or a list, the part pointed at
    applies: (on) => !PartKinds.includes(row(on).kind) || !!on.part,
    action: (on) => ({
      label: 'Select',
      icon: 'mouse-pointer-click',
      run: run(on, 'selection.set', () => (on.part ? { part: on.part } : { target: target(on) })),
    }),
  },
  {
    id: 'core.node.add',
    kinds: PartKinds,
    able: (on) => has(on, 'selection.add'),
    // with nothing to add to, it would be Select
    applies: (on) => !!on.part && !on.plugin.models.selection.summary.value.empty && !isSelected(on),
    action: (on) => ({
      label: 'Add to selection',
      icon: 'plus',
      run: run(on, 'selection.add', () => ({ part: on.part })),
    }),
  },
  {
    id: 'core.node.deselect',
    kinds: PartKinds,
    able: (on) => has(on, 'selection.remove'),
    applies: isSelected,
    action: (on) => ({
      label: 'Remove from selection',
      icon: 'minus',
      run: run(on, 'selection.remove', () => ({ part: on.part })),
    }),
  },
  {
    id: 'core.node.select-points',
    kinds: ['measurement'],
    able: (on) => has(on, 'selection.set', 'measurement.list'),
    action: (on) => ({
      label: 'Select its points',
      icon: 'mouse-pointer-click',
      // its exact atoms, not widened to the picking level
      run: () =>
        void measurement(on).then(
          (m) => m && on.run('selection.set', { target: pointsTarget(m), granularity: 'element' }),
        ),
    }),
  },
  {
    // its options where they are edited, open at this one
    id: 'core.node.edit-measurement',
    kinds: ['measurement'],
    common: 4,
    able: (on) => leadsTo(on.plugin, SelectionView, 'measure'),
    action: (on) => ({
      label: 'Edit in Selection',
      icon: 'sliders-horizontal',
      run: () => {
        measurementWanted(on.plugin).set(row(on).id);
        void on.run('view.show-section', { view: SelectionView, section: 'measure' });
      },
    }),
  },
  {
    id: 'core.node.make-component',
    kinds: ['structure', 'group:components'],
    common: { 'group:components': 1 },
    able: (on) => has(on, 'component.add', 'selection.set'),
    action: (on) => ({
      label: 'Make a component',
      icon: 'plus',
      reason: nothingSelected(on),
      run: run(on, 'component.add', () => ({ target: 'selection', structures: [row(on).structure] })),
    }),
  },
  {
    id: 'core.node.add-representation',
    kinds: ['component', 'volume', 'particles'],
    common: { component: 4, volume: 1, particles: 1 },
    applies: (on) => {
      const { tree } = on;
      if (!tree) return !!on.adds?.length;
      if (row(on).kind === 'component') return derive(tree.types, (t) => t.length > 0);
      return row(on).kind === 'volume'
        ? has(on, 'volume.add-representation') && !!tree.volumes.rows
        : has(on, 'particles.add-representation') && !!tree.particles.rows;
    },
    action: (on) => ({
      label: 'Add representation',
      short: 'Add',
      icon: 'plus',
      items: () => {
        const { kind, id } = row(on);
        const { tree } = on;
        if (!tree) return on.adds ?? [];
        if (kind === 'volume') return tree.volumes.rows?.adds(id!) ?? [];
        if (kind === 'particles') return tree.particles.rows?.adds(id!) ?? [];
        return tree.types.value.map((t) => ({
          id: `type:${t.value}`,
          label: t.label,
          run: run(on, 'representation.set', () => ({ target: target(on), type: t.value })),
        }));
      },
    }),
  },
  {
    id: 'core.node.color',
    kinds: ['component'],
    common: 5,
    able: (on) => has(on, 'representation.color-by'),
    applies: (on) =>
      on.plugin.models.themes ? derive(on.plugin.models.themes.catalog, () => themesOf(on).length > 0) : false,
    action: (on) => ({
      label: 'Color…',
      icon: 'palette',
      items: () =>
        themesOf(on).map((t) => ({
          id: `color:${t.name}`,
          label: t.label,
          run: run(on, 'representation.color-by', () => ({ target: target(on), theme: t.name })),
        })),
    }),
  },
  ...Modify.map(
    ([by, label, icon], i): RowActionPart => ({
      id: `core.node.modify.${by}`,
      kinds: ['component'],
      able: (on) => has(on, 'selection.set', 'component.modify'),
      action: (on) => ({
        label,
        icon,
        separated: i === 0,
        // greyed with why, as the canvas's menu's
        reason: nothingSelected(on),
        run: run(on, 'component.modify', () => ({ ref: row(on).id, by, target: 'selection' })),
      }),
    }),
  ),
  {
    id: 'core.node.move',
    kinds: ['structure', 'volume', 'particles', 'shape'],
    common: { shape: 1 },
    able: (on) => has(on, 'move.start') && leadsTo(on.plugin, SelectionView, 'move'),
    action: (on) => ({ label: 'Move…', icon: 'move-3d', run: () => void move(on) }),
  },
  {
    id: 'core.density.stream',
    kinds: ['structure', 'group:other', 'density'],
    common: { 'group:other': 1, density: 1 },
    applies: (on) => {
      const d = density(on);
      const structure = row(on).structure!;
      return d
        ? derive([d.streamState, d.failures, d.unread(structure)], (s, _, unread) => {
            const now = s.get(structure);
            return (
              unread === undefined && !now?.on && !d.failed(structure) && (row(on).kind === 'density' || !!now?.offered)
            );
          })
        : false;
    },
    action: (on) => switched(density(on)?.eye(row(on).structure!), 'Stream density', 'cloud'),
  },
  {
    id: 'core.density.stop',
    kinds: ['density'],
    common: 1,
    applies: (on) => {
      const d = density(on);
      const structure = row(on).structure!;
      return d ? derive([d.streamState, d.failures], (s) => !!s.get(structure)?.on && !d.failed(structure)) : false;
    },
    action: (on) => switched(density(on)?.eye(row(on).structure!), 'Stop streaming', 'eye-off'),
  },
  {
    id: 'core.density.retry',
    kinds: ['density'],
    common: 1,
    applies: (on) => {
      const d = density(on);
      const structure = row(on).structure!;
      return d
        ? derive([d.streamState, d.failures, d.unread(structure)], (_s, _f, unread) => {
            return unread !== undefined || d.failed(structure) || d.isBehind(structure);
          })
        : false;
    },
    action: (on) => {
      const d = density(on);
      const structure = row(on).structure!;
      return switched(d?.failed(structure) ? d.eye(structure) : d?.rereading(structure), 'Retry', 'refresh-cw');
    },
  },
  {
    id: 'core.node.clip',
    kinds: ['component', 'representation', 'volume'],
    common: { volume: 2 },
    able: (on) => has(on, 'clipping.add') && leadsTo(on.plugin, SelectionView, 'clipping'),
    action: (on) => ({ label: 'Clip this…', icon: 'scissors', run: () => void clip(on) }),
  },
  {
    id: 'core.node.slab',
    kinds: ['component', 'representation', 'volume'],
    able: (on) => has(on, 'clipping.add') && leadsTo(on.plugin, SelectionView, 'clipping'),
    action: (on) => ({ label: 'Slab through this…', icon: 'layers', run: () => void clip(on, 'slab') }),
  },
  {
    // checked while its legend is on the canvas, by itself or with all of them; the view's, no undo step
    id: 'core.node.legend',
    kinds: ['representation'],
    common: 6,
    able: (on) => has(on, 'representation.set-legend'),
    applies: (on) => !!on.plugin.models.lookMenu?.hiddenLegends,
    action: (on) => {
      const id = row(on).id!;
      const shown = representationLegendShown(on.plugin, id);
      return {
        label: 'Show legend',
        icon: 'swatch-book',
        on: shown,
        run: () => void showRepresentationLegend((c, args) => on.run(c, args), id, !shown.value),
      };
    },
  },
  {
    id: 'core.sequence.fit',
    kinds: ['group:sequence'],
    able: (on) => has(on, 'sequence.fit'),
    // of the structure whose sequence shows; read as the menu opens: the band says no zoom
    applies: (on) => on.plugin.models.sequence.structure.value === row(on).structure,
    action: () => ({ command: 'sequence.fit', icon: 'scan' }),
  },
  ...SequenceItems.map(
    (item, i): RowActionPart => ({
      id: `core.sequence.${item}`,
      kinds: ['group:sequence'],
      ...(item === 'add-track' ? { common: 1 } : {}),
      action: (on) => {
        const read = () => sequenceMenu(on.plugin, (id, args) => on.run(id, args), row(on).structure!)[i];
        const { id: _, items, ...now } = read();
        const why = () => read().reason as string | undefined;
        // its choices as they are when it opens
        return {
          ...now,
          reason: derive(on.plugin.models.sequence.bands, why),
          ...(items ? { items: () => read().items as readonly MenuItem[] } : {}),
        } as ReturnType<RowActionPart['action']>;
      },
    }),
  ),
  {
    id: 'core.scene.load-density',
    kinds: ['section:volumes'],
    common: 1,
    able: (on) => opensCommands(on.plugin, { command: 'data.load-volume' }),
    action: (on) => ({
      label: 'Load density…',
      icon: 'plus',
      run: run(on, 'view.open-commands', () => ({ command: 'data.load-volume' })),
    }),
  },
  {
    id: 'core.scene.load-file',
    kinds: ['section:particles', 'section:shapes'],
    common: 1,
    able: (on) => leadsTo(on.plugin, 'core.tab.home'),
    action: (on) => ({
      label: 'Load a file…',
      icon: 'plus',
      run: run(on, 'view.open', () => ({ view: 'core.tab.home' })),
    }),
  },
  {
    id: 'core.scene.measure',
    kinds: ['section:measurements'],
    common: 1,
    able: (on) => has(on, 'measurement.add') && leadsTo(on.plugin, SelectionView, 'measure'),
    action: (on) => ({
      label: 'Measure…',
      icon: 'plus',
      run: run(on, 'view.show-section', () => ({ view: SelectionView, section: 'measure' })),
    }),
  },
  {
    id: 'core.node.reset-transform',
    kinds: ['structure'],
    able: (on) => has(on, 'structure.reset-transform'),
    action: (on) => ({
      label: 'Reset transform',
      icon: 'rotate-ccw' as IconRef,
      run: run(on, 'structure.reset-transform', () => ({ structure: row(on).id })),
    }),
  },
  {
    // its own values of the look's defaults go (the tree's palette mark leads here)
    id: 'core.node.follow-look',
    kinds: ['representation'],
    able: (on) => has(on, 'representation.follow-look'),
    applies: (on) => {
      const { looks, scene } = on.plugin.models;
      if (!looks) return false;
      return derive(scene.node(row(on).id!), (n) => !!n && looks.overrides(n.id).length > 0);
    },
    action: (on) => ({
      label: 'Reset to the scene’s look',
      icon: 'rotate-ccw',
      run: run(on, 'representation.follow-look', () => ({ ref: row(on).id })),
    }),
  },
  {
    // its number in a text: ChimeraX's `#1` (plugin › Scene › Numbers)
    id: 'core.node.copy-number',
    kinds: ['structure'],
    applies: (on) => !!clipboardCopy().copy && on.plugin.models.scene.numberOf(row(on).id!) !== undefined,
    action: (on) => {
      const number = `#${on.plugin.models.scene.numberOf(row(on).id!)}`;
      return { label: `Copy ${number}`, icon: 'copy', run: () => clipboardCopy().copy?.(number) };
    },
  },
  {
    id: 'core.node.rename',
    kinds: ['component'],
    able: (on) => !!on.tree && has(on, 'component.rename'),
    action: (on) => ({ label: 'Rename', icon: 'pencil', run: () => on.tree?.renaming.set(row(on).id) }),
  },
  {
    id: 'core.node.remove',
    kinds: [...Object.keys(Removes), 'place'],
    able: (on) => row(on).kind === 'place' || has(on, Removes[row(on).kind][0]),
    applies: (on) => row(on).kind !== 'place' || (placeOf(on)?.rows.made(placeOf(on)!.row) ?? false),
    action: (on) => ({
      label: 'Remove',
      icon: 'trash-2',
      danger: true,
      separated: true,
      run: () => {
        const r = row(on);
        const place = placeOf(on);
        if (place) return void place.rows.remove(place.row);
        const [command, arg] = Removes[r.kind];
        const id = r.id!;
        // the row dims with the press (`cell:<ref>/removed`), back when it is refused
        void on.plugin.commands.transactions.edit<boolean>(
          {
            key: removedKey(id),
            read: derive(on.plugin.models.scene.node(id), (n) => !n),
            label: 'Remove',
            send: (_, o) => on.run(command, { [arg]: id }, o),
          },
          true,
        );
      },
    }),
  },
  {
    // the row's eye, in words: the inspector's one button while there is nothing to show (viewer › Scene › Other rows)
    id: 'core.place.show',
    kinds: ['place'],
    common: 1,
    applies: (on) => {
      const place = placeOf(on);
      return place?.rows.offered(place.row) ?? false;
    },
    action: (on) => {
      const place = placeOf(on);
      const eye = place?.rows.switchOf(place.row);
      const failed = eye?.failed as ReadonlyState<string | undefined> | undefined;
      return switched(eye, failed ? derive(failed, (f) => (f ? 'Retry' : 'Show')) : 'Show', 'eye');
    },
  },
  {
    // an extension's row with nothing for its structure: dismissed, a later load asks again
    id: 'core.place.hide',
    kinds: ['place'],
    applies: (on) => {
      const place = placeOf(on);
      const gone = place?.rows.unavailable(place.row);
      return gone ? derive(gone, (why) => why !== undefined) : false;
    },
    action: (on) => ({
      label: 'Hide',
      icon: 'eye-off',
      run: () => {
        const place = placeOf(on);
        place?.rows.hide(place.row);
      },
    }),
  },
];

/** An extension's row of the Extras, with what runs it; none for another row, or once it is gone. */
function placeOf(on: RowsOn) {
  if (row(on).kind !== 'place') return undefined;
  const rows = on.tree?.other.rows;
  const r = on.tree?.rowOf(row(on).key);
  return rows && r ? { rows, row: r } : undefined;
}
