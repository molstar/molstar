/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The command menu's rows from plain text (plugin › Loading › Entries): an entry's id, by the sources' own `reads`, and
// a file's web address. By the text alone: nothing is asked before a pick.

import type { CommandMenuItem } from '@molstar/ui/commands/types';
import { locationName } from '@molstar/core/util/location-name';
import type { StructRowsContext } from '../../commands/menu-contribution.js';
import type { DataConfig } from '../../load/config.js';
import type { FormatRegistry } from '../../load/registry.js';
import { loadSubject } from '../../load/subject.js';
import { oneLine } from '../../security/text.js';

export function loadRows(
  text: string,
  { commands, models, failed }: StructRowsContext,
  entries: DataConfig['data']['entries'],
  formats: FormatRegistry,
): CommandMenuItem[] {
  const t = text.trim();
  /** A row that runs the load as the person's, while its command is composed; why it cannot now, as its own row says. */
  const row = (id: string, key: string, label: string, args: object, more: object = {}): CommandMenuItem[] => {
    const command = commands.registered(id);
    if (!command) return [];
    const reason = commands.blocked(command);
    return [
      {
        id: `${id}:${key}`,
        label,
        ...(command.icon ? { icon: command.icon } : {}),
        ...more,
        ...(reason ? { reason } : {}),
        run: () => commands.press(id, { ...args }),
      },
    ];
  };
  const ofEntries = Object.entries(entries).flatMap(([source, { label, reads }]) => {
    let ids: unknown;
    try {
      ids = reads?.(t);
    } catch (e) {
      failed(e);
    }
    if (typeof ids !== 'string' || !ids) return [];
    // a number is a residue or a year sooner than an entry
    const guess = /^\d+$/.test(ids) ? { isGuess: true } : {};
    return row('data.load-entry', source, `Load ${loadSubject({ ids })} from ${label}`, { source, ids }, guess);
  });
  const url = webAddress(t);
  // a page's address is no file: its name's ending is one the app reads
  const [format] = url ? formats.byExtension(formats.extensionOf(url.pathname)) : [];
  if (!url || !format) return ofEntries;
  const what = format.category === 'session' ? 'Open session' : format.category === 'mvs' ? 'Open MolViewSpec' : 'Load';
  const isReplaced = what !== 'Load' && models.scene.roots.value.length > 0;
  // both ends of a long name, the end of a long host (whose it is): together they fit a phone
  const name = cut(oneLine(locationName(t), 200), 12, 11);
  const label = `${what} ${name} from ${cut(url.host, 0, 24)}${isReplaced ? ' (replaces the scene)' : ''}`;
  const may = models.readPolicy?.check(t, 'person');
  return [
    ...ofEntries,
    ...row('data.load-url', '', label, { url: t }, may && !may.allowed ? { reason: may.reason } : {}),
  ];
}

/** `text` with its middle left out past `head` and `tail` letters. */
function cut(text: string, head: number, tail: number): string {
  const letters = Array.from(text);
  return letters.length <= head + tail + 1
    ? text
    : `${letters.slice(0, head).join('')}…${letters.slice(-tail).join('')}`;
}

function webAddress(text: string): URL | undefined {
  if (!/^https?:\/\/\S+$/i.test(text)) return undefined;
  try {
    return new URL(text);
  } catch {
    return undefined;
  }
}
