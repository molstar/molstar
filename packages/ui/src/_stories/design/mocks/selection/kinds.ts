/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The mock's kinds and their rows: file, folder, shape, the selection, symbol. Each row says what it did in the log.

import type { ContextMenuItem } from '../../../../components/context-menu/context-menu.js';
import { type Target, ContextMenus, SelectionKind } from './menus.js';
import { PickPath } from './grammar.js';
import type { Store } from './store.js';

/** The menus of a store: `kindOf` by the item, its path, the selection's menu where the thing is selected. */
export function makeMenus(store: Store, onTarget?: (t: Target | undefined) => void): ContextMenus {
  const { items } = store;
  const name = (t: Target) =>
    t.kind === SelectionKind
      ? `${store.selection.size} items`
      : (items.byId.get(t.id)?.name ?? t.id.replace(/^sym:/, ''));
  const row = (id: string, label: string, t: Target, extra: Partial<ContextMenuItem> = {}): ContextMenuItem => ({
    id,
    label,
    run: () => store.say(`${label.replace('…', '')}: ${name(t)}`),
    ...extra,
  });
  const readOnly = (t: Target) => (items.inArchive(t.id) ? 'Archived items are read-only' : undefined);

  const menus = new ContextMenus({
    kindOf: (t) => t.kind,
    title: (t, path) =>
      t.kind === SelectionKind
        ? `${store.selection.size} items selected`
        : path
          ? path.steps
              .slice(0, path.at + 1)
              .map((s) => items.get(s.id).name)
              .join(' › ')
          : name(t),
    steps: (t) => {
      if (t.kind === SelectionKind || t.kind === 'symbol') return undefined;
      const steps = items.path(t.id).map((i) => ({ kind: i.kind, id: i.id }));
      return new PickPath(steps, steps.length - 1);
    },
    // a target in the selection: itself, its file's or folder's (a shape of a selected file)
    inSelection: (t) =>
      t.kind !== 'symbol' && store.selection.size > 0 && items.path(t.id).some((i) => store.selection.has(i.id)),
    onTarget: (t) => {
      store.hover(t && t.kind !== SelectionKind ? t.id : undefined);
      onTarget?.(t);
    },
  });

  menus.route('file', {
    rows: (t) => [
      row('open', 'Open', t, { shortcut: 'Enter' }),
      row('open-tab', 'Open in a new tab', t),
      row('rename', 'Rename', t, { shortcut: 'F2', disabled: readOnly(t) }),
      row('duplicate', 'Duplicate', t, { shortcut: 'mod+D' }),
      row('copy-path', 'Copy path', t),
      row('move', 'Move to…', t, { disabled: readOnly(t) }),
      row('archive', 'Archive', t, { disabled: items.inArchive(t.id) ? 'Already archived' : undefined }),
      row('properties', 'Properties', t, { shortcut: 'mod+I' }),
    ],
    more: (t) => [
      row('compress', 'Compress', t),
      row('export', 'Export…', t),
      row('delete', 'Delete', t, { icon: 'trash-2', disabled: readOnly(t) }),
    ],
  });
  // another contributor's row into the same kind, after a named row
  menus.contribute('file', [{ id: 'share', label: 'Share', run: () => store.say('Share') }], 'rename');

  menus.route('folder', {
    rows: (t) => [
      row('new-file', 'New file', t, { disabled: readOnly(t) }),
      row('rename', 'Rename', t, { shortcut: 'F2', disabled: readOnly(t) }),
      row('duplicate', 'Duplicate', t, { shortcut: 'mod+D' }),
      row('copy-path', 'Copy path', t),
      row('archive', 'Archive', t, { disabled: items.inArchive(t.id) ? 'Already archived' : undefined }),
      row('properties', 'Properties', t, { shortcut: 'mod+I' }),
      row('delete', 'Delete', t, { icon: 'trash-2', disabled: readOnly(t) }),
    ],
  });

  menus.route('shape', {
    rows: (t) => [
      row('select-file', 'Select its file', t),
      row('recolor', 'Recolor', t),
      row('duplicate', 'Duplicate', t, { shortcut: 'mod+D' }),
      row('front', 'Bring to front', t),
      row('back', 'Send to back', t),
      row('flip', 'Flip', t),
      row('rotate', 'Rotate', t),
      row('align', 'Align', t),
      row('group', 'Group…', t),
      row('properties', 'Properties', t, { shortcut: 'mod+I' }),
    ],
    more: (t) => [row('export-image', 'Export as image…', t), row('delete', 'Delete shape', t, { icon: 'trash-2' })],
  });

  menus.route(SelectionKind, {
    rows: (t) => {
      const n = store.selection.size;
      const inArchive = [...store.selection].some((k) => items.inArchive(k));
      return [
        row('move', `Move ${n} items to…`, t, { disabled: inArchive ? 'Archived items are read-only' : undefined }),
        row('archive', `Archive ${n} items`, t),
        row('duplicate', 'Duplicate', t, { shortcut: 'mod+D' }),
        row('compare', 'Compare', t, { disabled: n === 2 ? undefined : 'Pick exactly two items' }),
        row('copy-paths', 'Copy paths', t),
        row('properties', 'Properties', t),
        row('compress', 'Compress', t),
        row('export', 'Export…', t),
        row('delete', `Delete ${n} items`, t, {
          icon: 'trash-2',
          disabled: inArchive ? 'Archived items cannot be deleted' : undefined,
        }),
        row('clear', 'Clear the selection', t, { run: () => store.port.clear() }),
      ];
    },
  });

  menus.route('symbol', {
    rows: (t) => [row('go', 'Go to definition', t), row('refs', 'Find references', t), row('copy', 'Copy name', t)],
  });
  return menus;
}
