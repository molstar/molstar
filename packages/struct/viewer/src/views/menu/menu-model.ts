/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The command menu's state, with no DOM (viewer › Command menu): whether it is open and where (a group, one command
// alone), the plugin's menu model (the formats, the groups shown from `groupMin`, the prefixes, the commands' own
// forms), where a command lives (Open in, ⌥↵). The view draws `@molstar/ui`'s `CommandMenu` over the stage from it.

import { leadsTo } from '../leads.js';
import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { CommandManager } from '@molstar/ui/commands/manager';
import type { CommandArgs, CommandDefinition } from '@molstar/ui/commands/types';
import type { CommandFormView } from '@molstar/ui/commands/command-menu/types';
import type { StructPlugin } from '@molstar/struct-plugin';
import { createStructMenu, type StructMenu } from '@molstar/struct-plugin/commands/menu';

/** Where a command lives (F-CMD-6): the view (a part id or its last segment) and its section; `title` names it. */
export interface MenuPlace {
  readonly view: string;
  readonly section?: string;
  readonly title: string;
}

/** The menu's part of the viewer spec (`viewerSpec.menu`). */
export interface StructViewerMenuSpec {
  /** A group only for this many commands or more (3); 0 every group. */
  readonly groupMin?: number;
  /** `centred` (a modal over the stage, wherever opened from) or `anchored` (under its button, locked to its group). */
  readonly placement?: 'centred' | 'anchored';
  /** Where commands whose work needs a panel live, by command id (Open in, ⌥↵). */
  readonly places?: Readonly<Record<string, MenuPlace>>;
  /** The commands' own forms by id (`@molstar/ui`'s `CommandFormView`). */
  readonly forms?: Readonly<Record<string, CommandFormView>>;
}

export const DefaultMenuPlaces: Readonly<Record<string, MenuPlace>> = {
  'export.image': { view: 'core.tab.export', title: 'Export' },
};

/** Where and how the menu is open. */
export interface MenuOpened {
  /** The group it browses. */
  readonly group?: string;
  /** Opened for one command (its sentence is the menu: Esc closes it, EC-7). */
  readonly direct: boolean;
  /** The text it starts with. */
  readonly initial?: string;
  /** What it was opened for (a family's target): offered to every command picked in it. */
  readonly values?: CommandArgs;
  /** The button it was opened from (an anchored menu opens under it). */
  readonly anchor?: Element;
}

/**
 * What to open the menu at: a group (a family's button; `values`, the family's target, are then offered to every
 * command picked in it), a command with values (a row's menu), or the text.
 */
export interface MenuRequest {
  readonly group?: string;
  readonly command?: string;
  readonly values?: CommandArgs;
  readonly initial?: string;
  readonly anchor?: Element;
}

export type MenuOpenResult = { readonly ok: true } | { readonly ok: false; readonly reason: string };

export class CommandMenuModel {
  readonly #opened = new State<MenuOpened | undefined>(undefined);
  readonly #menu: StructMenu<CommandFormView>;
  readonly placement: 'centred' | 'anchored';
  readonly #places: Readonly<Record<string, MenuPlace>>;

  /**
   * A preset's preview drawn on the canvas now (`models.lookMenu.preview`, not skipped): the menu steps aside meanwhile
   * (viewer › Command menu), so the structure under it shows.
   */
  get previewing(): ReadonlyState<boolean> {
    this.#previewing ??= derive(
      (this.plugin.models as { lookMenu?: StructPlugin['models']['lookMenu'] }).lookMenu?.preview ??
        new State(undefined),
      (p) => !!p && !p.skipped,
    );
    return this.#previewing;
  }
  #previewing: ReadonlyState<boolean> | undefined;

  constructor(
    readonly plugin: StructPlugin,
    spec: StructViewerMenuSpec = {},
    /** Opens a view (`view.open`), for Open in. */
    private readonly openView: (view: string, section?: string) => void = () => {},
    /** The stage's narrow width (`layout.cornerRowBelowPx`): below it the menu takes the stage's whole width. */
    readonly narrowBelow: number = 560,
  ) {
    this.#menu = createStructMenu<CommandFormView>(plugin, {
      groupMin: spec.groupMin ?? 3,
      ...(spec.forms ? { forms: spec.forms } : {}),
    });
    this.placement = spec.placement ?? 'centred';
    this.#places = spec.places ?? DefaultMenuPlaces;
  }

  /** Open: where; closed: none. */
  get opened(): ReadonlyState<MenuOpened | undefined> {
    return this.#opened.asReadonly;
  }

  get commands() {
    return this.plugin.commands;
  }

  /** The plugin's manager as `@molstar/ui`'s (it is that manager; its `run` and `group` are typed by the table). */
  get manager(): CommandManager<any> {
    return this.plugin.commands as unknown as CommandManager<any>;
  }

  /** The parts' prefixes, then the host's (the plugin's menu model). */
  get prefixes() {
    return this.#menu.prefixes;
  }

  /** The parts' rows of a plain text (the plugin's menu model). */
  rowsOf(text: string) {
    return this.#menu.rowsOf(text);
  }

  /** The commands' own forms that are registered now, by id. */
  forms(): Readonly<Record<string, CommandFormView>> {
    const out: Record<string, CommandFormView> = {};
    for (const id of this.#menu.formIds()) out[id] = this.#menu.formOf(id)!;
    return out;
  }

  /** Where a command lives (Open in, ⌥↵), when the spec names a place for it. */
  placeOf(command: CommandDefinition<any>): { title: string; open(): void } | undefined {
    const place = Object.hasOwn(this.#places, command.id) ? this.#places[command.id] : undefined;
    return place && leadsTo(this.plugin, place.view, place.section)
      ? { title: place.title, open: () => this.openView(place.view, place.section) }
      : undefined;
  }

  /**
   * Opens the menu (F-CMD-1): at a group when it is shown (else at the top, a group of fewer than `groupMin` commands
   * listing under its area), or on one command alone, its values set (EC-7). A command that does not ask runs at once;
   * one that cannot run says why and nothing opens.
   */
  open(request: MenuRequest = {}): MenuOpenResult {
    const anchor = request.anchor ? { anchor: request.anchor } : {};
    // open already: the menu goes first (its view closes what it showed), then opens where asked
    if (this.#opened.value) this.close();
    if (request.command) {
      const r = this.commands.open(request.command, request.values ? { values: request.values } : {});
      if (r.kind === 'blocked') return { ok: false, reason: r.reason };
      if (r.kind === 'ran') return { ok: true };
      if (r.kind === 'loading') {
        // its part loads first (ui's commands §4.2.1): its form shows once it asks; opened elsewhere meanwhile, it does not
        void r.result.then((then) => then.kind === 'form' && this.#opened.set({ direct: true, ...anchor }));
        return { ok: true };
      }
      this.#opened.set({ direct: true, ...anchor });
      return { ok: true };
    }
    const group = request.group !== undefined && this.#shown(request.group) ? request.group : undefined;
    this.commands.close();
    this.#opened.set({
      direct: false,
      ...(request.values ? { values: request.values } : {}),
      ...(group !== undefined ? { group } : {}),
      ...(request.initial ? { initial: request.initial } : {}),
      ...anchor,
    });
    return { ok: true };
  }

  /** Closes it (an open sentence too). */
  close(): void {
    if (!this.#opened.value) return;
    this.commands.close();
    this.#opened.set(undefined);
  }

  /** Open or closed, as the rail's corner item and mod+K do. */
  toggle(): void {
    if (this.#opened.value) this.close();
    else this.open();
  }

  dispose(): void {
    this.close();
    this.#menu.dispose();
  }

  #shown(group: string): boolean {
    this.commands.children(undefined);
    return this.commands.groups.value.some((g) => g.id === group);
  }
}
