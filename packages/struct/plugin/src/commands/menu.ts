/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The command menu's model (plugin › Commands › Menu), DOM-free and apart from the main entry (a host that draws no
// menu loads none of it): what `@molstar/ui`'s `CommandMenu` is given besides the manager. The first one installs the
// formats port (`target` and the parts') and the groups shown from `groupMin` commands; a lazy part that loads later
// joins both, and every menu's prefixes. Each adds the prefixes (the parts', then the host's: the first char wins, a
// later one is said once; a lazy part's declared ones until it loads) and the commands' own forms by id (the viewer's views, opaque here: found only while the
// command is registered).

import type { CommandMenuItem, CommandMenuPrefix } from '@molstar/ui/commands/types';
import type { StructPlugin, StructPluginInternals } from '../plugin.js';
import { codeMessage } from '../reporting/codes.js';
import type { StructMenuContext } from './menu-contribution.js';
import { menuFormats } from './menu-formats.js';
import { DefaultGroupMin, MenuGroups } from './menu-groups.js';
import type { MenuHost, MenuPart } from './menu-host.js';
import type { StructCommandManager } from './table.js';

export interface StructMenuOptions<F> {
  /** A group only for this many commands or more (`viewerSpec.menu.groupMin`, 3); 0 every group. */
  readonly groupMin?: number;
  /** The host's prefixes, after the parts'. */
  readonly prefixes?: readonly CommandMenuPrefix[];
  /** The commands' own forms by command id (`viewerSpec.editors`' by-command entries). */
  readonly forms?: Readonly<Record<string, F>>;
}

export interface StructMenu<F = unknown> {
  readonly commands: StructCommandManager;
  /** The parts' prefixes (a lazy part's once it loaded), then the host's; one char once. */
  readonly prefixes: readonly CommandMenuPrefix[];
  /** The parts' rows of a plain text, in composition order (`CommandMenu`'s `rowsOf`). */
  rowsOf(text: string): readonly CommandMenuItem[];
  /** A command's own form, while the command is registered (a generated one is made first). */
  formOf(id: string): F | undefined;
  /** The ids that have a form and a registered command now. */
  formIds(): readonly string[];
  /** Its `groupMin` released: the one held before it (another menu's) applies again. */
  dispose(): void;
}

/**
 * A lazy part's prefix before it loads (plugin › Extensions › Lazy): its rows the loaded part's own prefix of the same
 * char once it is in (from the next keystroke: an open menu reads its rows as the text changes); until then one row
 * that says it is loading, which the first text after the prefix starts; a failed load says why, and its row retries.
 */
function stubPrefix(
  plugin: StructPlugin,
  host: MenuHost,
  ctx: StructMenuContext,
  owner: string,
  title: string,
  declared: Pick<CommandMenuPrefix, 'char' | 'title' | 'placeholder'>,
): CommandMenuPrefix {
  const real = () => {
    const part = (host.parts as readonly MenuPart[]).find((p) => p.id === owner);
    return part?.menu?.prefixes?.({ ...ctx, ...plugin.commands.context.value }).find((p) => p.char === declared.char);
  };
  return {
    ...declared,
    // the rows read again as the part loads or fails: the loaded part's rows replace "Loading…" as it lands
    changed: plugin.extensions.list,
    items: (text) => {
      const own = real();
      if (own) return own.items(text);
      const info = plugin.extensions.list.value.find((e) => e.id === owner);
      // loaded without this prefix (its stub declared more than it brings): no rows
      if (info?.state === 'loaded') return [];
      if (info?.state === 'failed') {
        return [
          {
            id: `${owner}:failed`,
            label: `${title} could not load: ${info.error?.message ?? ''}`,
            detail: 'Try again',
            icon: 'circle-alert',
            run: () => {
              void plugin.extensions.load(owner);
              return true;
            },
          },
        ];
      }
      if (info?.state !== 'loading') void plugin.extensions.load(owner);
      return [{ id: `${owner}:loading`, label: `Loading ${title}…`, icon: 'loader-circle', run: () => true }];
    },
  };
}

/** The formats and the shown groups, once per plugin: the first menu model's. */
function install(host: MenuHost, commands: StructCommandManager) {
  if (host.shown) return;
  host.setFormats(menuFormats(host.parts));
  host.show(new MenuGroups(commands));
  host.onPart = () => host.setFormats(menuFormats(host.parts));
}

/** A menu model's minimum, until its release; the latest still held applies, every group when none is. */
function holdMin(host: MenuHost, min: number): () => void {
  const hold = { min };
  host.mins.push(hold);
  host.shown?.setMin(min);
  return () => {
    const i = host.mins.indexOf(hold);
    if (i < 0) return;
    host.mins.splice(i, 1);
    host.shown?.setMin(host.mins.at(-1)?.min ?? 0);
  };
}

type MenuCode = 'struct.menu.prefix-taken' | 'struct.menu.prefix-failed' | 'struct.menu.rows-failed';

/** The menu's model over a plugin: its prefixes and forms, the manager's groups shown from `groupMin` commands. */
export function createStructMenu<F = unknown>(plugin: StructPlugin, options: StructMenuOptions<F> = {}): StructMenu<F> {
  const internals = plugin as StructPluginInternals;
  const host = internals.menuHost;
  const commands = plugin.commands;
  install(host, commands);
  const release = holdMin(host, options.groupMin ?? DefaultGroupMin);

  const said = new Set<string>();
  const say = (code: MenuCode, owner: string, values: object) => {
    const key = `${code}|${owner}|${JSON.stringify(values)}`;
    if (said.has(key)) return;
    said.add(key);
    const severity = code === 'struct.menu.prefix-taken' ? 'warning' : 'error';
    internals.log.report({ code, severity, message: codeMessage(code, { owner, ...values }), source: owner });
  };
  const context = (): StructMenuContext => ({
    ...commands.context.value,
    commands,
    config: plugin.config,
  });
  const read = (): CommandMenuPrefix[] => {
    const ctx = context();
    const out: CommandMenuPrefix[] = [];
    const owners = new Map<string, string>();
    const add = (owner: string, list: readonly CommandMenuPrefix[]) => {
      for (const prefix of list) {
        const taken = owners.get(prefix.char);
        if (taken !== undefined) say('struct.menu.prefix-taken', owner, { char: prefix.char, by: taken });
        else {
          owners.set(prefix.char, owner);
          out.push(prefix);
        }
      }
    };
    for (const part of host.parts as readonly MenuPart[]) {
      if (!part.menu?.prefixes) continue;
      try {
        add(part.id, part.menu.prefixes(ctx));
      } catch (e) {
        say('struct.menu.prefix-failed', part.id, { message: e instanceof Error ? e.message : String(e) });
      }
    }
    // a lazy part's declared prefixes, until it loads: typing one loads it (plugin › Extensions › Lazy)
    const loaded = new Set(host.parts.map((p) => p.id));
    for (const part of plugin.spec.extensions ?? []) {
      if (!('stub' in part) || loaded.has(part.id) || !part.stub.prefixes?.length) continue;
      add(
        part.id,
        part.stub.prefixes.map((p) => stubPrefix(plugin, host, ctx, part.id, part.title, p)),
      );
    }
    add('host', options.prefixes ?? []);
    return out;
  };
  // read again only when a part loaded
  let version = host.version;
  let prefixes = read();

  const forms = options.forms ?? {};
  return {
    commands,
    get prefixes() {
      if (version !== host.version) {
        version = host.version;
        prefixes = read();
      }
      return prefixes;
    },
    rowsOf(text) {
      const ctx = context();
      return (host.parts as readonly MenuPart[]).flatMap((part) => {
        const failed = (e: unknown) =>
          say('struct.menu.rows-failed', part.id, { message: e instanceof Error ? e.message : String(e) });
        try {
          return part.menu?.rowsOf?.(text, { ...ctx, failed }) ?? [];
        } catch (e) {
          failed(e);
          return [];
        }
      });
    },
    formOf: (id) => (Object.hasOwn(forms, id) && commands.get(id) ? forms[id] : undefined),
    formIds: () => Object.keys(forms).filter((id) => commands.registered(id)),
    dispose: release,
  };
}
