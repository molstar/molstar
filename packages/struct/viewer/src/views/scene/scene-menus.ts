/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A node row's "…" menu (viewer › Scene › Tree › Menus): each item runs its command as the person's, by ref (EC-33);
// a representation's Show legend an on-off row; Focus the selection's where the node holds part of it.

import type { MenuItem } from '@molstar/ui/components/context-menu/context-menu';
import type { SceneNode } from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';
import { showRepresentationLegend } from '../looks/theme-help.js';
import { legendsShown } from '../looks/stage-looks.js';
import { holdsSelection } from '../selection/selection-bar.js';
import type { SceneRow } from './scene-row.js';
import type { SceneTreeModel } from './scene-tree.js';

/** The menu of a node's row (the structure menu: views' Scene). */
export function nodeMenu(tree: SceneTreeModel, n: SceneNode, row: SceneRow): MenuItem[] {
  const run = (id: string, args: object) => () => void tree.host.run(id, args);
  // Focus: the selection where the node holds part of it (as the canvas's selection menu), else the node (viewer ›
  // Scene › Tree › Menus); read when it runs
  const focus: MenuItem = {
    id: 'focus',
    label: 'Focus',
    icon: 'focus',
    run: () =>
      void tree.host.run('focus.set', {
        target: holdsSelection(tree.host.plugin, { select: { node: n.id } }) ? 'selection' : `@${n.id}`,
      }),
  };
  const has = (id: string) => tree.has(id);
  // Clip this…: a plane through what the row draws (Front away), or a slab through it, active (its editor open in
  // Selection's Clipping, its handles shown), the selection left as it is
  const clip: MenuItem[] = has('clipping.add')
    ? [
        { id: 'clip', label: 'Clip this…', icon: 'scissors', run: () => void tree.clipThis(n.id) },
        { id: 'slab', label: 'Slab through this…', icon: 'layers', run: () => void tree.clipThis(n.id, 'slab') },
      ]
    : [];
  // Move…: the move tool on the row's model, Selection's Move open (viewer › Scene › Tree)
  const move: MenuItem[] = has('move.start')
    ? [{ id: 'move', label: 'Move…', icon: 'move-3d', run: () => void tree.moveThis(n.id) }]
    : [];
  const target = tree.target(row);
  const select: MenuItem[] =
    target && has('selection.set')
      ? [{ id: 'select', label: 'Select', icon: 'mouse-pointer-click', run: run('selection.set', { target }) }]
      : [];
  switch (n.kind) {
    case 'structure': {
      const presets = tree.host.plugin.models.presets?.catalog.value.filter((p) => p.kind === 'representation') ?? [];
      return [
        ...(presets.length
          ? [
              {
                id: 'preset',
                label: 'Preset',
                icon: 'sparkles' as const,
                run: () => {},
                items: presets.map(
                  (p, i): MenuItem => ({
                    id: `preset:${p.id}`,
                    label: p.title,
                    separated: i > 0 && p.group !== presets[i - 1].group,
                    run: run('structure.apply-preset', { target: `@${n.id}`, preset: p.id }),
                  }),
                ),
              },
            ]
          : []),
        ...(has('focus.set') ? [focus] : []),
        ...select,
        ...(has('selection.set')
          ? [
              {
                id: 'add-component',
                label: 'Add a component of the selection',
                icon: 'plus' as const,
                run: run('component.add', { target: 'selection', structures: [n.id] }),
              },
            ]
          : []),
        ...move,
        ...(tree.volumes.density?.structureMenu(n.id) ?? []),
        {
          id: 'reset-transform',
          label: 'Reset transform',
          run: run('structure.reset-transform', { structure: n.id }),
        },
        {
          id: 'remove',
          label: 'Remove',
          icon: 'trash-2',
          separated: true,
          run: run('structure.remove', { structure: n.id }),
        },
      ];
    }
    case 'component': {
      const structure = tree.host.plugin.models.scene.structureOf(n.id);
      const themes = tree.host.plugin.models.themes;
      const colors = themes
        ? themes.catalog.value.filter((t) => !structure || themes.appliesNow([structure], t.name) !== 'none')
        : [];
      const empty = tree.host.plugin.models.selection.summary.value.empty;
      const modify: MenuItem[] = has('selection.set')
        ? (
            [
              ['union', 'Include the selection', 'squares-unite'],
              ['subtract', 'Subtract the selection', 'squares-subtract'],
              ['intersect', 'Intersect with the selection', 'squares-intersect'],
            ] as const
          ).map(([by, label, icon], i) => ({
            id: `modify:${by}`,
            label,
            icon,
            separated: i === 0,
            // greyed with why, as the canvas's menu's
            ...(empty ? { reason: 'Nothing is selected' } : {}),
            run: run('component.modify', { ref: n.id, by, target: 'selection' }),
          }))
        : [];
      return [
        ...(has('focus.set') ? [focus] : []),
        ...select,
        ...(tree.types.length
          ? [
              {
                id: 'add-representation',
                label: 'Add representation',
                icon: 'plus' as const,
                run: () => {},
                items: tree.types.map((t) => ({
                  id: `type:${t.value}`,
                  label: t.label,
                  run: run('representation.set', { target: `@${n.id}`, type: t.value }),
                })),
              },
            ]
          : []),
        ...(colors.length && has('representation.color-by')
          ? [
              {
                id: 'color',
                label: 'Set coloring',
                icon: 'palette' as const,
                run: () => {},
                items: colors.map((t) => ({
                  id: `color:${t.name}`,
                  label: t.label,
                  run: run('representation.color-by', { target: `@${n.id}`, theme: t.name }),
                })),
              },
            ]
          : []),
        ...modify,
        ...clip,
        { id: 'rename', label: 'Rename', icon: 'pencil', run: () => tree.renaming.set(n.id) },
        {
          id: 'remove',
          label: 'Remove',
          icon: 'trash-2',
          separated: true,
          run: run('component.remove', { ref: n.id }),
        },
      ];
    }
    case 'representation':
      return [
        ...select,
        ...clip,
        ...legendItem(tree, n),
        { id: 'remove', label: 'Remove', icon: 'trash-2', run: run('representation.remove', { ref: n.id }) },
      ];
    case 'entity':
    case 'chain':
    case 'residue':
      return [...(tree.focus?.entitiesMenu(n, tree.node(n.parent ?? '').value?.label) ?? []), ...select];
    case 'volume':
      return [
        ...tree.volumes.menu(row),
        ...move,
        ...clip,
        ...(has('volume.remove')
          ? [{ id: 'remove', label: 'Remove', icon: 'trash-2' as const, run: run('volume.remove', { ref: n.id }) }]
          : []),
      ];
    case 'volume-representation':
      return tree.volumes.menu(row);
    case 'particles':
      // Add representation › and Focus (the rows'), then Move… and Remove (viewer › Particles › Rows)
      return [
        ...tree.particles.menu(row),
        ...move,
        ...(has('particles.remove')
          ? [{ id: 'remove', label: 'Remove', icon: 'trash-2' as const, run: run('particles.remove', { ref: n.id }) }]
          : []),
      ];
    case 'particles-representation':
      return tree.particles.menu(row);
    case 'shape':
      return [
        ...move,
        ...(has('shape.remove')
          ? [{ id: 'remove', label: 'Remove', icon: 'trash-2' as const, run: run('shape.remove', { ref: n.id }) }]
          : []),
      ];
    case 'measurement':
      return has('measurement.remove')
        ? [{ id: 'remove', label: 'Remove', icon: 'trash-2', run: run('measurement.remove', { ref: n.id }) }]
        : [];
    default:
      return [];
  }
}

/**
 * Show legend (viewer › Scene › Tree › Menus): an on-off row, checked while the representation's legend is not hidden
 * (`lookMenu.hiddenLegends`); a press runs `representation.set-legend` (the view's, no undo step). Shown again while
 * the person hid every legend (`view.legends`), the corner is shown too: what the press asks to see.
 */
function legendItem(tree: SceneTreeModel, n: SceneNode): MenuItem[] {
  const plugin = tree.host.plugin;
  const hidden = plugin.models.lookMenu?.hiddenLegends;
  if (!hidden || !tree.has('representation.set-legend')) return [];
  // checked while its legend is on the canvas: not hidden, and the corner shown (off until a person asks: the spec)
  const on = !hidden.value.has(n.id) && legendsShown(plugin).value;
  return [
    {
      id: 'legend',
      label: 'Show legend',
      icon: 'swatch-book',
      on,
      run: () => void showRepresentationLegend(plugin, (id, args) => tree.host.run(id, args), n.id, !on),
    },
  ];
}

/**
 * Whether a row has items of the viewer's own in its "…": by its kind, without making the menu (`has`: the plugin has
 * the command).
 */
export function rowHasMenu(row: SceneRow, has: (command: string) => boolean): boolean {
  if (row.type === 'focus') return row.focus !== 'recent-fold';
  if (row.type === 'density') return true;
  if (row.type === 'group' && row.group === 'sequence') return true;
  if (row.type !== 'node') return false;
  switch (row.kind) {
    case 'structure':
    case 'component':
    case 'representation':
      return true;
    case 'entity':
    case 'chain':
    case 'residue':
      return has('focus.set') || has('selection.set');
    case 'volume':
      return has('volume.remove') || has('clipping.add') || has('move.start');
    case 'volume-representation':
      return has('volume.remove');
    case 'particles':
      return has('particles.remove') || has('particles.focus') || has('move.start');
    case 'particles-representation':
      return has('particles.remove');
    case 'shape':
      return has('move.start') || has('shape.remove');
    case 'measurement':
      return has('measurement.remove');
    default:
      return false;
  }
}
