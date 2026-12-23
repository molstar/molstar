/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import { CommandManager } from '@molstar/ui/commands/manager';
import type { FieldGesture } from '@molstar/ui/components/field/field-binding';
import { ListSelection } from '@molstar/ui/components/selection/list-selection';
import { historyCommands } from '@molstar/ui/history/history-commands';
import { HistoryModel } from '@molstar/ui/history/history-model';
import type { CropBox } from '@molstar/ui/picture/crop-box';

// The album: what the page shows and does, without React and without a document.

export interface Photo {
  readonly id: string;
  readonly title: string;
  readonly album: string;
  /** Its light, percent. */
  readonly light: number;
  readonly paper: string;
  readonly crop?: CropBox;
}

export const Papers = [
  ['gloss', 'Gloss'],
  ['matte', 'Matte'],
  ['cotton', 'Cotton'],
] as const;

const photo = (album: string, id: string, light = 100): Photo => ({ id, title: id, album, light, paper: 'matte' });
const Taken = [
  photo('Coast', 'Harbor at dawn', 90),
  photo('Coast', 'Lighthouse'),
  photo('Coast', 'Low tide'),
  photo('Hills', 'First snow', 115),
  photo('Hills', 'Two ridges'),
];

const person = { kind: 'person' };

export function createAlbum() {
  const photos = new State<readonly Photo[]>(Taken);
  const picked = new State<ReadonlySet<string>>(new Set(['Two ridges']));
  const open = new State<ReadonlySet<string>>(new Set(['Coast', 'Hills']));
  const menu = new State(false);

  // The tree's rows: the albums, and the photos of the open ones
  const albums = [...new Set(Taken.map((p) => p.album))];
  const rows = derive(open, (o) =>
    albums.flatMap((a) => [a, ...(o.has(a) ? Taken.filter((p) => p.album === a).map((p) => p.id) : [])]),
  );
  const isAlbum = (row: string) => albums.includes(row);
  const selection = new ListSelection<string>({
    port: { value: picked, set: (keys) => picked.set(new Set(keys)), clear: () => picked.set(new Set()) },
    rows: () => rows.value,
    disabled: isAlbum,
  });
  const label = (row: string) => derive(photos, (all) => all.find((p) => p.id === row)?.title || row);
  const chosen = derive([photos, picked], (all, ids) => all.filter((p) => ids.has(p.id)));
  // The last one picked, on the picture's place
  const shown = derive(chosen, (c) => c.at(-1));
  const crop = derive(shown, (p) => p?.crop);

  // One undo step an edit: a drag's from its press to its release, a text's from its first letter, anything else at once
  const history = new HistoryModel<readonly Photo[]>({
    checkpoint: () => photos.value,
    restore: async (before) => photos.set(before),
  });
  const change = (patch: Partial<Photo>) =>
    photos.set(photos.value.map((p) => (picked.value.has(p.id) ? { ...p, ...patch } : p)));
  const gesture = (label: string): FieldGesture => {
    let before = photos.value;
    return {
      begin: () => void (before = photos.value),
      commit: () => void (photos.value !== before && history.record(label, person, before)),
      cancel: () => photos.set(before),
    };
  };
  const step = (label: string, patch: Partial<Photo>) => {
    const g = gesture(label);
    change(patch);
    g.commit();
  };

  // What the commands see. The history's states are in it: whether a command can run is asked again when it changes.
  const { undoBlocked, canRedo } = history;
  const context = derive([chosen, undoBlocked, canRedo], (photos, undo, redo) => ({ photos, undo, redo }));
  const commands = new CommandManager({ context, formats: { get: () => undefined } });
  commands.register([
    ...historyCommands(history),
    {
      id: 'menu.open',
      title: 'Commands',
      category: 'Album',
      shortcut: { key: 'k', mod: true },
      effect: 'view',
      listed: false,
      run: () => (menu.set(true), {}),
    },
    {
      id: 'photo.paper',
      title: 'Print on',
      category: 'Photo',
      when: (ctx) => ctx.photos.length > 0 || 'Pick a photo first',
      params: () => ({
        paper: {
          kind: 'select',
          label: 'Paper',
          defaultValue: 'gloss',
          options: Papers.map(([value, label]) => ({ value, label })),
        },
      }),
      run: (args) => (step('Set the paper', { paper: String(args.paper) }), {}),
    },
  ]);
  return {
    picked,
    open,
    menu,
    rows,
    isAlbum,
    label,
    selection,
    chosen,
    shown,
    crop,
    history,
    commands,
    change,
    gesture,
    step,
  };
}

export type Album = ReturnType<typeof createAlbum>;
