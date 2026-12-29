/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { isMenuKey } from '../keys/keys.js';
import { Button } from '../components/button/button.js';
import { cardHeader, cardTitle } from '../components/card/floating-card.js';
import { changedProps } from './badge.js';
import { type MenuItem, type MenuAt, openMenu } from '../components/context-menu/context-menu.js';
import { Icon, type IconRef } from '../components/icon/icon.js';
import { ScrollArea } from '../components/scroll-area/scroll-area.js';
import { type Child, Show } from '../dom/index.js';
import { classes } from './_generated/view.module.css.js';
import type { ViewRef } from './layout.js';
import { ViewHost } from './view-host.js';
import type { ShellModel, ShellViewContext, ShellViewDef, ViewPlacement } from './shell-model.js';
import { CutText } from '../components/cut-text/cut-text.js';
import { cutLineClass } from '../components/cut-text/cut.js';

export { lazyView, ViewHost } from './view-host.js';

/** The context a view of `ref` is rendered with; `placement` is read where it is now (a view moves). */
export function viewContext(
  shell: ShellModel,
  ref: ViewRef,
  placement: ViewPlacement | (() => ViewPlacement),
): ShellViewContext {
  const i = ref.indexOf('#');
  return {
    shell,
    ref,
    key: i < 0 ? undefined : ref.slice(i + 1),
    subject: shell.subject(ref),
    focus: shell.focus(ref),
    get placement() {
      return typeof placement === 'function' ? placement() : placement;
    },
    close: () => shell.close(ref, { by: 'person' }),
    pane: shell.panePort(ref),
  };
}

/**
 * A view's body (styles §8.4): one `ScrollArea` holding it, or, `fill`, a box it fills and scrolls itself; then the slot
 * its `ViewFooter` moves into, under the scroll (it stays while the content scrolls, out of the scroll's fade and bar).
 * The slot is the body's own, so a footer goes with its view when the view moves (a body is kept across moves).
 */
export function viewBody(def: ShellViewDef, ctx: ShellViewContext): HTMLElement {
  return (
    <div class={classes.bodyWrap} data-view-body="">
      {def.fill ? (
        <div class={classes.fill}>
          <ViewHost renderer={def.render} ctx={ctx} class={classes.fillHost} />
        </div>
      ) : (
        <ScrollArea class={classes.body} contentClass={classes.bodyContent} chain={ctx.placement === 'band'}>
          <ViewHost renderer={def.render} ctx={ctx} class={classes.bodyHost} />
        </ScrollArea>
      )}
      <div class={classes.footerSlot} data-view-footer="" />
    </div>
  ) as HTMLElement;
}

/**
 * @internal A kept body moved to `placement`: in a band the wheel goes on from its ends to the band's own scroll area
 * and the page (`ScrollArea`'s `chain`, set as `viewBody` sets it), elsewhere it stops there.
 */
export function chainBody(body: HTMLElement, placement: ViewPlacement): void {
  body.querySelector(':scope > [data-axis]')?.toggleAttribute('data-chain', placement === 'band');
}

export interface ViewFrameProps {
  readonly shell: ShellModel;
  readonly ref: ViewRef;
  readonly def: ShellViewDef;
  readonly placement: ViewPlacement;
  /**
   * `rail`: the header is a rail button tall (a docked group beside the rail, styles §8); default 32. `none`: no header
   * (a `canvas` view alone in its pane, shell §2.1: a canvas has no chrome above it; the frame is named by the view's title).
   */
  readonly head?: 'rail' | 'header' | 'none';
  /** In place of the title: a strip of tabs (a group of several views not at the rail). */
  readonly tabs?: Child;
  /**
   * The layout menu's entries (Float, Dock, Split below, …), asked for when it opens: a right-click or Shift+F10 on the
   * header; with `menuButton`, a ⋯ button too.
   */
  readonly menu?: () => readonly MenuItem[];
  readonly menuButton?: boolean;
  /** Its ✕: what the host does (a layer, a window, a pane close it; a docked view is hidden where it is). */
  readonly onClose?: () => void;
  /** Its fold button (a docked group's, shell §3.1): `icon` toward where the group folds to. */
  readonly fold?: { readonly run: () => void; readonly icon: IconRef; readonly unfold?: boolean };
  /**
   * Its Back, before the title, while `target` (the view it returns to) is set: a card opened from another returns
   * there (shell §3.6), named by where it goes.
   */
  readonly back?: { readonly target: ReadonlyState<ViewRef | undefined>; readonly go: () => void };
  /** The header's element, for a window to drag by. */
  readonly headerRef?: (el: HTMLElement) => void;
  /** The body, made elsewhere (the shell keeps a view's body while it moves); default: made here (`viewBody`). */
  readonly body?: Node;
  readonly class?: string;
  readonly id?: string;
}

/**
 * The frame every view is shown in (styles §8): a header (its title or its tabs, the view's own actions, its menu, then
 * ✕ and a docked group's fold button at its outer end: shell §3.1) and a body that scrolls (one `ScrollArea`), or that the view fills (`fill`, a view that
 * scrolls its own parts). The same in a docked group, a window, a card, a page and a modal, so a view looks the same
 * wherever a person puts it.
 */
export function ViewFrame(props: ViewFrameProps) {
  const { shell, ref, def } = props;
  const ctx = viewContext(shell, ref, props.placement);
  // Unique on the page: the shell's own prefix (two shells), the ref encoded one to one (`a#b` and `a_b` differ).
  const titleId = `${props.id ?? `${shell.uid}-view-${idPart(ref)}`}-title`;
  // Its pane's own title when it gave one (an instance: "Stage D", shell §2.1), else the view's.
  const title = shell.paneTitle(ref);
  const heading = def.heading ?? title;
  const landmark = props.placement === 'docked' || props.placement === 'sheet' || props.placement === 'stage';
  // The header's end (shell §3.1): ✕ (the open view hidden where it is) and the fold button (the group folds), at the
  // header's outer end, the fold button last.
  const closeButton = props.onClose ? (
    <Button
      variant="ghost"
      icon={<Icon name="x" />}
      title={derive(title, (t) => shell.labels.close(t))}
      class={classes.headerButton}
      onClick={() => props.onClose?.()}
    />
  ) : null;
  // The fold button carries the view's changed mark (shell §3.2): a group folded to its header has no other button.
  const foldTitle = derive(title, (t) =>
    props.fold?.unfold ? shell.labels.unfoldGroup(t) : shell.labels.foldGroup(t),
  );
  const foldButton = props.fold ? (
    <Button
      variant="ghost"
      icon={<Icon name={props.fold.icon} />}
      title={foldTitle}
      class={classes.headerButton}
      data-fold=""
      {...changedProps(shell, ref, foldTitle)}
      onClick={() => props.fold?.run()}
    />
  ) : null;
  const openViewMenu = (at: MenuAt, from: Element) => {
    const items = props.menu?.();
    if (items?.length) openMenu(at, items, { from });
  };
  return (
    // A region (a landmark) where nothing around it names it: docked and in the sheet; a window, card, page and modal
    // are named by their host (a dialog, a region), which a second landmark of the same name would only repeat.
    (
      <section
        class={props.class ? `${classes.frame} ${props.class}` : classes.frame}
        role={landmark ? undefined : 'none'}
        aria-labelledby={landmark && !props.tabs && props.head !== 'none' ? titleId : undefined}
        aria-label={landmark && (props.tabs || props.head === 'none') ? title : undefined}
        data-placement={props.placement}
        data-msui-view={ref}
      >
        <header
          class={`${cardHeader} ${classes.header}`}
          data-head={props.head ?? 'header'}
          hidden={props.head === 'none'}
          ref={(el: HTMLElement) => props.headerRef?.(el)}
          onContextMenu={(e: MouseEvent) => {
            // A tab's own menu is the tab's.
            if (!props.menu || (e.target as Element).closest('[role="tab"]')) return;
            e.preventDefault();
            openViewMenu({ x: e.clientX, y: e.clientY }, e.currentTarget as Element);
          }}
          onKeyDown={(e: KeyboardEvent) => {
            if (!props.menu || !isMenuKey(e)) return;
            if ((e.target as Element).closest('[role="tab"]')) return;
            e.preventDefault();
            openViewMenu({ below: e.target as Element }, e.target as Element);
          }}
        >
          {props.back ? (
            <Show when={props.back.target}>
              {(target) => (
                <Button
                  variant="ghost"
                  icon={<Icon name="chevron-left" />}
                  title={derive(shell.paneTitle(target), (t) => shell.labels.back(t))}
                  class={classes.headerButton}
                  onClick={() => props.back?.go()}
                />
              )}
            </Show>
          ) : null}
          {props.tabs ??
            (typeof heading === 'function' ? (
              // A heading that is a view (a wordmark) is drawn as it is: not cut (its own size).
              <h2 class={`${cardTitle} ${classes.title}`} id={titleId} data-view="" aria-label={title}>
                {heading()}
              </h2>
            ) : (
              <div class={`${cutLineClass} ${classes.words}`} data-tip-overflow="" data-cut-line="">
                <h2 class={`${cardTitle} ${classes.title}`} id={titleId}>
                  <CutText text={heading} part />
                </h2>
                {def.kind !== undefined ? (
                  <span class={classes.kind} data-tip-part="">
                    {def.kind}
                  </span>
                ) : null}
              </div>
            ))}
          {def.actions ? <ViewHost renderer={def.actions} ctx={ctx} class={classes.actions} /> : null}
          {props.menu && props.menuButton ? (
            <span
              class={classes.headerButton}
              ref={(el: HTMLElement) => el.firstElementChild?.setAttribute('aria-haspopup', 'menu')}
            >
              <Button
                variant="ghost"
                icon={<Icon name="ellipsis" />}
                title={derive(title, (t) => shell.labels.layoutMenu(t))}
                onClick={(e: MouseEvent) => {
                  const button = e.currentTarget as HTMLElement;
                  openViewMenu({ below: button }, button);
                }}
              />
            </span>
          ) : null}
          {closeButton}
          {foldButton}
        </header>
        {props.body ?? viewBody(def, ctx)}
      </section>
    ) as HTMLElement
  );
}

/**
 * A ref as a part of an element id, one to one: letters, digits and `-` as they are, every other character (`_`
 * included) as `_<hex>_`.
 */
export function idPart(ref: string): string {
  return ref.replace(/[^A-Za-z0-9-]/g, (c) => `_${c.codePointAt(0)!.toString(16)}_`);
}
