/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The stand-in data: folders of files, each file drawn as one or two shapes on a canvas. No app's words.

export type Kind = 'folder' | 'file' | 'shape';

export interface Item {
  readonly id: string;
  readonly kind: Kind;
  readonly name: string;
  readonly parent?: string;
  /** A folder's color, the shapes' of its files. */
  readonly color?: string;
  /** A shape's form and place on the canvas (percent). */
  readonly form?: 'circle' | 'square' | 'triangle';
  readonly x?: number;
  readonly y?: number;
}

export const ArchiveId = 'f:archive';

const folders: readonly [string, string, string][] = [
  ['docs', 'Docs', '#3f7cc0'],
  ['pictures', 'Pictures', '#ed8a3f'],
  ['source', 'Source', '#3a9e6b'],
  ['archive', 'Archive', '#7b5ea7'],
];
const names = [
  ['notes.txt', 'plan.txt', 'todo.txt'],
  ['cover.png', 'logo.png', 'map.png'],
  ['main.ts', 'util.ts', 'view.ts'],
  ['old-notes.txt', 'draft.txt', 'backup.zip'],
];
const forms = ['circle', 'square', 'triangle'] as const;

/** The items: folders, their files, the files' shapes (placed on a grid, jittered by a fixed rule). */
export function makeItems(): Item[] {
  const items: Item[] = [];
  let n = 0;
  folders.forEach(([id, name, color], fi) => {
    items.push({ id: `f:${id}`, kind: 'folder', name, color });
    names[fi].forEach((file, i) => {
      const fid = `${id}/${file}`;
      items.push({ id: fid, kind: 'file', name: file, parent: `f:${id}` });
      for (let s = 0; s <= (i + fi) % 2; s++, n++) {
        items.push({
          id: `${fid}#${s}`,
          kind: 'shape',
          name: `Shape ${s + 1}`,
          parent: fid,
          form: forms[n % 3],
          x: 12 + (n % 5) * 19 + (n % 2) * 4,
          y: 12 + Math.floor(n / 5) * 22 + (n % 3) * 4,
        });
      }
    });
  });
  return items;
}

/** The lookups over the items. */
export class Items {
  readonly byId = new Map<string, Item>();
  constructor(readonly all: readonly Item[] = makeItems()) {
    for (const i of all) this.byId.set(i.id, i);
  }
  get(id: string): Item {
    return this.byId.get(id)!;
  }
  ofKind(kind: Kind): Item[] {
    return this.all.filter((i) => i.kind === kind);
  }
  children(id: string): Item[] {
    return this.all.filter((i) => i.parent === id);
  }
  /** The ancestors, the outermost first, then the item: folder › file › shape. */
  path(id: string): Item[] {
    const out: Item[] = [];
    for (let i: Item | undefined = this.get(id); i; i = i.parent ? this.get(i.parent) : undefined) out.unshift(i);
    return out;
  }
  folderOf(id: string): Item {
    return this.path(id)[0];
  }
  inArchive(id: string): boolean {
    return this.folderOf(id).id === ArchiveId;
  }
}
