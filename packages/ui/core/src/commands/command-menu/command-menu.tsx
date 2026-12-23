/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { deepActiveElement, effect, observeResize, onCleanup, rememberFocus, Show, trapTab } from '../../dom/index.js';
import { placeWhenLaid } from './place.js';
import type { CommandInvocation } from '../invocation.js';
import { state } from '../../state.js';
import { classes } from './_generated/command-menu.module.css.js';
import { FindMode } from './find-mode.js';
import { checkFindPrefixes, findSourceOf } from './find.js';
import { ListMode } from './list.js';
import { SentenceMode } from './sentence-mode.js';
import type { CommandMenuProps } from './types.js';

export type { CommandMenuItem, CommandMenuPrefix } from '../types.js';
export {
  type CommandMenuFind,
  DefaultFindLabels,
  type FindAnswer,
  type FindGroup,
  type FindLabels,
  FindMostRows,
  type FindResult,
  type FindSource,
} from './find.js';
export type {
  CommandFieldView,
  CommandFieldViewProps,
  CommandFormView,
  CommandMenuAssistant,
  CommandMenuProps,
  CommandViewProps,
} from './types.js';

/** An anchored menu's place: under the anchor, its left edge on the anchor's, kept inside the scrim. */
function placeUnder(scrim: HTMLElement, menu: HTMLElement | undefined, anchor: Element) {
  if (!menu) return;
  const box = scrim.getBoundingClientRect();
  const at = anchor.getBoundingClientRect();
  const left = Math.max(0, Math.min(at.left - box.left, box.width - menu.offsetWidth));
  menu.style.position = 'absolute';
  menu.style.left = `${left}px`;
  menu.style.top = `${Math.max(0, at.bottom - box.top)}px`;
}

/**
 * The command menu (commands §5): a modal dialog over its positioned container (a scrim fills it; the content behind
 * stays visible for previews). Empty, it browses (Recent, groups, categories); typed, it searches; a command with
 * params opens as its sentence, which is the editor: the caret in the active field's token, the field's choices under
 * it, the params past the sentence in an Options fold. A command that ran closes it; a failure keeps the sentence open
 * with its error. Closing gives the focus back to what opened it.
 */
export function CommandMenu(props: CommandMenuProps) {
  const { manager } = props;
  // Open, the menu wants every command: lazy ones are made now and follow changes while it is open (commands §4.2).
  onCleanup(manager.want());
  // The words the assistant proposed the open sentence from, until it closes.
  const proposed = state<string | undefined>(undefined);
  // Its own sentence: the `done` of that invocation's run closes the menu, nothing else's (a key's, a host's, the run
  // that opened the menu; commands §5.1). Back to the list without a run, it is forgotten (the manager closes the
  // invocation before it reports, so a run's `done` is matched by its result).
  let sentence: CommandInvocation<any> | undefined;
  effect(manager.active, (a) => {
    if (!a) {
      proposed.set(undefined);
      if (sentence && sentence.state.value.result === undefined) sentence = undefined;
    } else sentence = a;
  });
  effect(manager.outcomes, (o) => {
    if (o.kind !== 'done' || !sentence || sentence.state.value.result !== o.result) return;
    sentence = undefined;
    props.onClose();
  });
  onCleanup(() => manager.close());
  // Find (commands §5.6): opened for it (`findMode`), or by a source's prefix in the initial text or typed in the list;
  // back to the list with a text (`back`), unless opened for find alone.
  const find = props.find;
  // a find prefix never shadows the menu's own (`?` help included): refused here, where both are given
  if (find) checkFindPrefixes(find.sources, [...(props.prefixes ?? []).map((p) => p.char), '?']);
  const finding = state<{ text: string; byPrefix: boolean } | undefined>(
    find && props.findMode !== undefined
      ? { text: props.initial ?? '', byPrefix: false }
      : find && props.initial && findSourceOf(find.sources, props.initial)
        ? { text: props.initial, byPrefix: true }
        : undefined,
  );
  let back = props.initial;
  const toList = (text: string) => {
    back = text;
    finding.set(undefined);
  };
  const scope = typeof props.findMode === 'string' ? props.findMode : undefined;
  // where the focus goes when what opened it went (a run removed it): the host's, else nowhere (commands §5.1)
  const fallback = () => props.returnFocus?.() ?? undefined;
  const restore = rememberFocus(fallback);
  // what opened it: under `passThrough` the focus may have gone to nothing (a press on the canvas leaves it on the
  // page's body), and closing gives it back there too (commands §5.1)
  const opener = deepActiveElement();
  let menu: HTMLElement | undefined;
  onCleanup(() => {
    const now = deepActiveElement();
    if (props.passThrough && (!now || now === now.ownerDocument.body)) {
      const to = opener?.isConnected ? opener : fallback();
      if (to?.isConnected) {
        to.focus({ preventScroll: true });
        return;
      }
    }
    restore(menu);
  });
  const anchored = props.placement === 'anchored' && props.anchor ? props.anchor : undefined;
  // centred on what it commands (`within`: a stage, else the scrim, which fills it), once laid out and at each resize
  const centre = (scrim: HTMLElement) => {
    if (anchored || !props.within) return;
    placeWhenLaid(
      () => ({
        scrim: scrim.getBoundingClientRect(),
        target: (props.within?.(scrim) ?? scrim).getBoundingClientRect(),
      }),
      (box) => {
        if (!menu) return;
        menu.style.position = 'absolute';
        menu.style.left = `${box.left}px`;
        menu.style.top = `${box.top}px`;
        menu.style.width = `${box.width}px`;
      },
      (retry) => requestAnimationFrame(retry),
      props.narrowBelow !== undefined ? { narrowBelow: props.narrowBelow } : {},
    );
  };
  return (
    <div
      class={props.passThrough ? `${classes.scrim} ${classes.through}` : classes.scrim}
      data-placement={anchored ? 'anchored' : props.within ? 'within' : undefined}
      ref={(scrim: HTMLElement) => {
        // Anchored: under its button, inside the container (commands §5.1).
        if (anchored) queueMicrotask(() => placeUnder(scrim, menu, anchored));
        else if (props.within) {
          // after layout (the scrim connected, its stage sized); again whenever the scrim (the stage's size) changes
          requestAnimationFrame(() => centre(scrim));
          observeResize(scrim, () => centre(scrim));
        }
      }}
      onPointerDown={(e) => {
        if (e.target === e.currentTarget) props.onClose();
      }}
    >
      <div
        class={classes.menu}
        role="dialog"
        // not modal while what is behind stays usable (`passThrough`): no aria-modal, no Tab trap
        aria-modal={props.passThrough ? undefined : 'true'}
        aria-label="Commands"
        // the mark a host finds the menu by, whatever its label (commands §5.1)
        data-msui-command-menu=""
        ref={(el) => {
          menu = el;
        }}
        onKeyDown={(e) => {
          if (!props.passThrough) trapTab(e, e.currentTarget);
          // Escape anywhere in the menu not taken by what has the focus (a select's list) closes it.
          if (e.key !== 'Escape' || e.defaultPrevented) return;
          e.preventDefault();
          e.stopPropagation();
          props.onClose();
        }}
      >
        <Show
          when={manager.active}
          fallback={() => (
            <Show
              when={finding}
              fallback={() => (
                <ListMode
                  {...props}
                  {...(back !== undefined ? { initial: back } : {})}
                  onPropose={(t) => proposed.set(t)}
                  onFind={(_, text) => finding.set({ text, byPrefix: true })}
                />
              )}
            >
              {(f) =>
                find ? (
                  <FindMode
                    find={find}
                    initial={f.text}
                    {...(scope !== undefined ? { scope } : {})}
                    byPrefix={f.byPrefix}
                    {...(f.byPrefix || props.findMode === undefined ? { onBack: toList } : {})}
                    onClose={props.onClose}
                  />
                ) : null
              }
            </Show>
          )}
        >
          {(invocation) => (
            <SentenceMode
              manager={manager}
              invocation={invocation}
              proposed={proposed.asReadonly}
              onClose={props.onClose}
              {...(props.direct ? { direct: true } : {})}
              {...(props.openIn ? { openIn: props.openIn } : {})}
              {...(props.forms?.[invocation.command.id] ? { form: props.forms[invocation.command.id] } : {})}
              {...(props.options ? { options: props.options } : {})}
              {...(props.fieldViews ? { fieldViews: props.fieldViews } : {})}
            />
          )}
        </Show>
      </div>
    </div>
  );
}
