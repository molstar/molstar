/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { Button } from '../components/button/button.js';
import { ChangedMark, markedLabel } from './badge.js';
import { type ContextMenuItem, menuPressActive, openContextMenu } from '../components/context-menu/context-menu.js';
import { openRouteMenu } from '../components/context-menu/menu-routes.js';
import type { ContextMenus } from '../components/context-menu/routes.js';
import { Icon, type IconRef } from '../components/icon/icon.js';
import { ScrollArea } from '../components/scroll-area/scroll-area.js';
import {
  type Child,
  type ElementProps,
  type MaybeReactive,
  onCleanup,
  render,
  requireScope,
  Show,
  type ViewRenderer,
} from '../dom/index.js';
import { classes as formClasses } from '../components/params/_generated/params-form.module.css.js';
import { classes } from './_generated/view.module.css.js';
import type { ViewRef } from './layout.js';
import type { ShellLabels } from './shell-labels.js';
import type { ShellModel, ShellViewContext, ShellViewDef, ViewPlacement } from './shell-model.js';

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
        <ScrollArea class={classes.body} contentClass={classes.bodyContent}>
          <ViewHost renderer={def.render} ctx={ctx} class={classes.bodyHost} />
        </ScrollArea>
      )}
      <div class={classes.footerSlot} data-view-footer="" />
    </div>
  ) as HTMLElement;
}

/**
 * Mounts a contributed view (a `ViewRenderer`: this runtime's, a custom element, React's) into an element of its own,
 * in a child scope of the current one: paused with it (a folded section, a covered view), disposed with it.
 */
export function ViewHost<C>(props: { renderer: ViewRenderer<C>; ctx: C; class?: string }) {
  const owner = requireScope('ViewHost');
  const scope = owner.child();
  const host = (<div class={props.class ? `${classes.host} ${props.class}` : classes.host} />) as HTMLElement;
  const dispose = props.renderer.mount(host, props.ctx, scope);
  onCleanup(() => {
    dispose();
    scope.dispose();
  });
  return host;
}

/**
 * A renderer loaded on its first show (shell §2, Lazy views): `load` is asked when it is first mounted, once (what it
 * gave is kept). A load that fails draws one line in the view, "<what> could not load", with a Retry that asks again;
 * the app goes on. `labels` default to the shell's own (`ShellLabels.loadFailed`, `retry`).
 */
export function lazyView<C extends ShellViewContext>(
  load: () => Promise<ViewRenderer<C>>,
  options: { what: string; labels?: Partial<Pick<ShellLabels, 'loadFailed' | 'retry'>> },
): ViewRenderer<C> {
  let loaded: Promise<ViewRenderer<C>> | undefined;
  const get = () =>
    (loaded ??= new Promise<ViewRenderer<C>>((resolve) => resolve(load())).catch((e) => {
      loaded = undefined;
      throw e;
    }));
  return {
    mount(host, ctx, scope) {
      let stopped = false;
      let leave: (() => void) | undefined;
      const attempt = () => {
        leave?.();
        leave = undefined;
        get()
          .then((renderer) => {
            if (!stopped) leave = renderer.mount(host, ctx, scope);
          })
          .catch(() => {
            // a load that failed, or a renderer that threw as it mounted (asked for again at Retry)
            loaded = undefined;
            if (stopped) return;
            host.replaceChildren();
            const labels = { ...ctx.shell.labels, ...options.labels };
            leave = render(
              () => (
                <div class={classes.loadFailed} role="status">
                  <span>{labels.loadFailed(options.what)}</span>
                  <Button size="xs" variant="ghost" onClick={attempt}>
                    {labels.retry}
                  </Button>
                </div>
              ),
              host,
              scope,
            );
          });
      };
      attempt();
      return () => {
        stopped = true;
        leave?.();
      };
    },
  };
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
  readonly menu?: () => readonly ContextMenuItem[];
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
      size="sm"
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
  const marked = shell.changedViews.marked(ref);
  const foldButton = props.fold ? (
    <span class={classes.headerButton}>
      <Button
        variant="ghost"
        size="sm"
        icon={<Icon name={props.fold.icon} />}
        title={foldTitle}
        aria-label={markedLabel(shell.labels, foldTitle, marked)}
        data-fold=""
        onClick={() => props.fold?.run()}
      />
      <ChangedMark marked={marked} />
    </span>
  ) : null;
  let menuButton!: HTMLElement;
  const openMenu = (at?: { x: number; y: number }, from?: Element) => {
    const items = props.menu?.();
    if (!items?.length) return;
    const anchor = from ?? menuButton;
    const r = anchor.getBoundingClientRect();
    openContextMenu(
      anchor.closest<HTMLElement>('.msui-root') ?? document.body,
      at ?? { x: r.left, y: r.bottom },
      items,
    );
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
          class={classes.header}
          data-head={props.head ?? 'header'}
          hidden={props.head === 'none'}
          ref={(el: HTMLElement) => props.headerRef?.(el)}
          onContextMenu={(e: MouseEvent) => {
            // A tab's own menu is the tab's.
            if (!props.menu || (e.target as Element).closest('[role="tab"]')) return;
            e.preventDefault();
            openMenu({ x: e.clientX, y: e.clientY }, e.currentTarget as Element);
          }}
          onKeyDown={(e: KeyboardEvent) => {
            if (!props.menu || !((e.key === 'F10' && e.shiftKey) || e.key === 'ContextMenu')) return;
            if ((e.target as Element).closest('[role="tab"]')) return;
            e.preventDefault();
            openMenu(undefined, e.target as Element);
          }}
        >
          {props.back ? (
            <Show when={props.back.target}>
              {(target) => (
                <Button
                  variant="ghost"
                  size="sm"
                  icon={<Icon name="chevron-left" />}
                  title={derive(shell.paneTitle(target), (t) => shell.labels.back(t))}
                  class={classes.headerButton}
                  onClick={() => props.back?.go()}
                />
              )}
            </Show>
          ) : null}
          {props.tabs ?? (
            // A heading that is a view (a wordmark) is drawn as it is: not clipped, not faded (its own size).
            <h2
              class={classes.title}
              id={titleId}
              title={title}
              data-view={typeof heading === 'function' ? '' : undefined}
              aria-label={typeof heading === 'function' ? title : undefined}
            >
              {typeof heading === 'function' ? heading() : heading}
            </h2>
          )}
          {def.kind !== undefined && !props.tabs ? <span class={classes.kind}>{def.kind}</span> : null}
          {def.actions ? <ViewHost renderer={def.actions} ctx={ctx} class={classes.actions} /> : null}
          {props.menu && props.menuButton ? (
            <span
              class={classes.headerButton}
              ref={(el: HTMLElement) => {
                menuButton = el;
                el.firstElementChild?.setAttribute('aria-haspopup', 'menu');
              }}
            >
              <Button
                variant="ghost"
                size="sm"
                icon={<Icon name="ellipsis" />}
                title={derive(title, (t) => shell.labels.layoutMenu(t))}
                onClick={openMenu}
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

// ---------------------------------------------------------------------------------------------------------------------
// What a view is composed of (styles §8): so a view, an extension's too, never sets its own padding,
// gaps or type.

/**
 * A header that stays while its body scrolls (shell §3.1): the header a row of its own outside the scrolling element,
 * the body a `ScrollArea` under it. The view frame's own header and body are this rule; a panel inside a view (an
 * inspector, a section's details) takes it here, never a sticky row of its own.
 */
export function PinnedHeader(props: { header: Child; children: Child; label?: string; class?: string }) {
  return (
    <div
      class={props.class ? `${classes.pinned} ${props.class}` : classes.pinned}
      role={props.label ? 'group' : undefined}
      aria-label={props.label}
      data-msui-pinned=""
    >
      <div class={classes.pinnedHeader} data-msui-pinned-header="">
        {props.header}
      </div>
      <ScrollArea class={classes.pinnedBody}>{props.children}</ScrollArea>
    </div>
  );
}

/**
 * A row's "…" (styles §10, the row menu): a ghost button that opens the row's menu (`aria-haspopup="menu"`: it opens on
 * the press, `installMenuPress`), its press never picking the row. `when` false (a row with no menu now): an empty slot
 * of its width in its place, so the controls before it (the eye) keep one column on every row of a list. The menu is
 * the one a right-click on the row opens: `menu`, the target's route (context-menu §3) under the button; else `open`,
 * given the button.
 */
export function RowMore<T>(props: {
  label: MaybeReactive<string>;
  open?: (anchor: HTMLElement) => void;
  menu?: { readonly menus: ContextMenus<T>; readonly target: T };
  when?: ReadonlyState<boolean>;
}) {
  const open = (anchor: HTMLElement, e: MouseEvent) => {
    const menu = props.menu;
    if (!menu) return props.open?.(anchor);
    const root = anchor.closest<HTMLElement>('.msui-root') ?? (anchor.ownerDocument.body as HTMLElement);
    // a key's click rings the first row; a press's (its click run at once, `installMenuPress`) is the pointer's
    const keyboard = e.detail === 0 && !menuPressActive();
    openRouteMenu(root, menu.menus, menu.target, { below: anchor }, { keyboard });
  };
  const button = () => {
    const el = (
      <Button
        variant="ghost"
        size="xs"
        title={props.label}
        icon={<Icon name="ellipsis" />}
        onClick={(e: MouseEvent) => {
          e.stopPropagation();
          open(e.currentTarget as HTMLElement, e);
        }}
      />
    ) as HTMLElement;
    el.setAttribute('aria-haspopup', 'menu');
    return el;
  };
  return (
    <span class={classes.more} data-row-more="">
      {props.when ? <Show when={props.when}>{button}</Show> : button()}
    </span>
  );
}

/** A run of a view's content with the view's rhythm: blocks a step apart (`--msui-space-2`), at the view's inset. */
export function ViewStack(props: { children: Child; gap?: 'sections' | 'blocks'; class?: string }) {
  return (
    <div class={props.class ? `${classes.stack} ${props.class}` : classes.stack} data-gap={props.gap ?? 'blocks'}>
      {props.children}
    </div>
  );
}

/** A row of tools for the whole view (a search, filters, Add), above its content: a row high, at the inset. */
export function ViewToolbar(props: { children: Child; label?: string; class?: string }) {
  return (
    <div
      class={props.class ? `${classes.toolbar} ${props.class}` : classes.toolbar}
      role="toolbar"
      aria-label={props.label}
    >
      {props.children}
    </div>
  );
}

/**
 * What an empty view says (styles §8): what goes here and how to get it, one line, an action under it; at the
 * inset, not centered in a void.
 */
export function ViewEmpty(props: { children: Child; action?: Child }) {
  return (
    <div class={classes.empty}>
      <p class={classes.emptyText}>{props.children}</p>
      {props.action ? <div class={classes.emptyAction}>{props.action}</div> : null}
    </div>
  );
}

/**
 * A part of a view stacked over another (styles §8.4): as tall as its content (a list's rows), at most what the parts
 * under it leave (it scrolls then), the room left over under the last part; `fill` takes all the room instead (a list
 * in a `ViewSplit` part). Marked `data-view-part` (the styles read it).
 */
export function ViewPart(props: { children: Child; fill?: boolean }) {
  return <div {...viewPart(props.fill)}>{props.children}</div>;
}

/** A `ViewPart`'s props, for an element of a view's own that is the part (its handlers, its ref): spread on it. */
export function viewPart(fill?: boolean): { class: string; 'data-view-part': 'fill' | 'fit' } {
  return { class: classes.part, 'data-view-part': fill ? 'fill' : 'fit' };
}

/** An error in the content (not a toast): a line at the inset, in the danger color, with what to do. */
export function ViewError(props: { children: Child; action?: Child }) {
  return (
    <div class={classes.error} role="alert">
      <Icon name="circle-alert" />
      <span>{props.children}</span>
      {props.action ?? null}
    </div>
  );
}

/**
 * A view's footer of actions (an `ActionFooter`, Apply / Cancel): under the body's scroll, at the view's bottom, while
 * the content scrolls (styles §8.4). Written anywhere in the view, it moves itself into its body's footer slot once in
 * place, and goes with the view's scope. Outside a shell view (no slot) it stays where it is written.
 */
export function ViewFooter(props: { children: Child }) {
  const el = (<div class={classes.footer}>{props.children}</div>) as HTMLElement;
  queueMicrotask(() => {
    const slot = el.closest('[data-view-body]')?.querySelector(':scope > [data-view-footer]');
    if (slot && el.parentElement !== slot) slot.append(el);
  });
  onCleanup(() => el.remove());
  return el;
}

/**
 * A list or tree row (styles §8.5): an icon slot (kept when empty), the label, then a muted description on the same line,
 * what trails (a count, an action). Its label and description fade where they are cut off, and the row carries the
 * shell's side tooltip: while either is cut off, a card beside the view shows both whole (`data-tip-row`, from a pointer
 * over the text or the keyboard's focus on the row). `level` indents it a step per level (a tree: `--msui-tree-indent`).
 * `size: 'lg'` is a list's expanded view: a picture and two lines.
 */
export function ViewRow(
  props: {
    icon?: IconRef | Child;
    label: MaybeReactive<string>;
    description?: MaybeReactive<string>;
    trailing?: Child;
    /**
     * Content of the host's own in place of the label and description (a playback row in a tree): it fills the text
     * column and shrinks with it, its own sides the row's; `label` still names the row for a reader.
     */
    content?: Child;
    /**
     * No icon slot (`.msui-row-plain`): a list of facts, its text on the column; a list of things keeps the slot. A state
     * switches it in place (`data-plain`: a list whose compact view has no icons, its expanded view a picture).
     */
    plain?: boolean | ReadonlyState<boolean>;
    /**
     * `md` (default): one line, a row high (24). `lg`: a list's expanded view (styles §8.5), two rows high (48): a media
     * slot (64 × 44, a picture at its aspect, clipped to the small radius; kept when empty) in place of the icon slot,
     * the label over the description, each one line; what trails centred on the trailing column. A state switches it in
     * place (a list's view switch: no row is made again, the focus stays).
     */
    size?: MaybeReactive<'md' | 'lg'>;
    level?: number;
    class?: string;
  } & Omit<ElementProps<HTMLDivElement>, 'class' | 'children'>,
) {
  const { icon, label, description, trailing, content, plain, size, level, class: cls, ...rest } = props;
  const fixedPlain = plain === true;
  const base = fixedPlain ? `msui-row msui-row-plain ${classes.row}` : `msui-row ${classes.row}`;
  return (
    <div
      {...rest}
      class={cls ? `${base} ${cls}` : base}
      data-tip-row=""
      data-size={size === 'md' ? undefined : size}
      data-plain={typeof plain === 'object' ? derive(plain, (p) => (p ? '' : undefined)) : undefined}
      style={level ? `--msui-level: ${level}` : undefined}
    >
      {fixedPlain ? null : (
        <span class="msui-slot">{typeof icon === 'string' ? <Icon name={icon as IconRef} /> : (icon ?? null)}</span>
      )}
      {content !== undefined ? (
        <span class={classes.rowContent} aria-label={label}>
          {content}
        </span>
      ) : (
        <span class={classes.rowText}>
          <span class={classes.rowLabel} data-tip-part="">
            {label}
          </span>
          {description !== undefined ? (
            <span class={classes.rowDescription} data-tip-part="">
              {description}
            </span>
          ) : null}
        </span>
      )}
      {trailing !== undefined ? <span class={classes.rowTrailing}>{trailing}</span> : null}
    </div>
  );
}

/**
 * A row that turns a thing on or off (styles §8.5): a plain `ViewRow`, its label the row's width, a muted description
 * after it, what else trails (an action, a fold's toggle), then the switch at the end, always shown (it says the row's
 * state). One line, never a form's label column: a list of switches (behaviors, extensions) reads as a list.
 */
export function SwitchRow(
  props: {
    label: MaybeReactive<string>;
    description?: MaybeReactive<string>;
    /** Whether it is on: the switch's `aria-checked`. */
    on: ReadonlyState<boolean>;
    onChange(on: boolean): void;
    /** Before the switch: an action, a fold's toggle. */
    trailing?: Child;
  } & Omit<ElementProps<HTMLDivElement>, 'class' | 'children'>,
) {
  const { label, description, on, onChange, trailing, ...rest } = props;
  return (
    <ViewRow
      {...rest}
      plain
      label={label}
      description={description}
      trailing={
        <>
          {trailing ?? null}
          <button
            type="button"
            role="switch"
            class={formClasses.switch}
            aria-label={label}
            aria-checked={derive(on, (v) => String(v))}
            // it says the row's state: always shown, never a hover's action (styles §8.5)
            data-row-state=""
            onClick={() => onChange(!on.value)}
          >
            <span class={formClasses.knob} />
          </button>
        </>
      }
    />
  );
}

/**
 * A row's own options unfolded under it (styles §8.5, the row pattern): a well a form level in from the row's start
 * (under its icon), its content at the normal inner padding; a form in it keeps its section's value column (its box at
 * the section's edge, its labels a level in), so options and the section's forms read as one form. Opened by the row's
 * options toggle (pressed while open); mirrored right to left (logical sides).
 */
export function RowOptions(props: { children: Child; label?: string; id?: string }) {
  return (
    <div class={classes.rowOptions} role="group" aria-label={props.label} id={props.id} data-row-options="">
      {props.children}
    </div>
  );
}

/** A small heading inside a view (a group of rows without a fold): xs, muted, on the text column. */
export function ViewHeading(props: { children: Child }) {
  return <h3 class={classes.heading}>{props.children}</h3>;
}
