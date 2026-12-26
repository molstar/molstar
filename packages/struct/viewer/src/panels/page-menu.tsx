/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The command menu of a page's panels (viewer › Hosts › Panels alone, The command menu): at a group or one command, under
// the button pressed, in its panel's look. A chunk, loaded at the first press of a control that opens it.

import type { StructPlugin } from '@molstar/struct-plugin';
import { on, render, Show } from '@molstar/ui/dom';
import { CommandMenu } from '../views/menu/command-menu.js';
import { CommandMenuModel, type MenuRequest } from '../views/menu/menu-model.js';

/** Where it opens: the control pressed, and the root of the panel it is in. */
export interface MenuSpot {
  readonly root: HTMLElement;
  readonly anchor: Element;
}

const MenuMark = '[data-msui-command-menu]';

export class PageMenu {
  readonly #model: CommandMenuModel;
  #at: MenuSpot | undefined;
  #take: (() => void) | undefined;

  constructor(plugin: StructPlugin) {
    this.#model = new CommandMenuModel(
      plugin,
      { placement: 'anchored' },
      (view, section) =>
        void plugin.commands.run('view.open', { view, ...(section ? { section } : {}) }, { origin: 'person' }),
    );
  }

  /** Opens it there; a second press of what it is under closes it. Returns why it cannot. */
  open(request: MenuRequest, at: MenuSpot): string | undefined {
    const again = this.#model.opened.value && this.#at?.anchor === at.anchor;
    this.close();
    if (again) return undefined;
    const r = this.#model.open({ ...request, anchor: at.anchor });
    if (!r.ok) return r.reason;
    this.#at = at;
    this.#draw(at);
    return undefined;
  }

  close(): void {
    this.#model.close();
    this.#take?.();
    this.#take = undefined;
  }

  /** A panel went, with its root. */
  left(root: HTMLElement): void {
    if (this.#at?.root === root) this.close();
  }

  dispose(): void {
    this.close();
    this.#model.dispose();
  }

  #draw({ root, anchor }: MenuSpot) {
    const model = this.#model;
    const host = document.createElement('div');
    host.style.display = 'contents';
    root.append(host);
    const stop = render(() => {
      // a press outside closes it, but one on its button, which is its own to answer
      on<PointerEvent>(
        document,
        'pointerdown',
        (e) => {
          const path = e.composedPath();
          if (path.includes(anchor) || path.some((n) => n instanceof Element && n.matches(`${MenuMark}, [popover]`)))
            return;
          model.close();
        },
        { capture: true },
      );
      return (
        <Show when={model.opened}>
          {(now) => (
            <CommandMenu
              manager={model.manager}
              onClose={() => model.close()}
              prefixes={model.prefixes}
              rowsOf={(text) => model.rowsOf(text)}
              forms={model.forms()}
              openIn={(c) => model.placeOf(c)}
              passThrough
              placement="anchored"
              anchor={anchor}
              {...(now.group !== undefined ? { group: now.group } : {})}
              {...(now.values ? { values: now.values } : {})}
              {...(now.direct ? { direct: true } : {})}
            />
          )}
        </Show>
      );
    }, host);
    this.#take = () => {
      stop();
      host.remove();
    };
  }
}
