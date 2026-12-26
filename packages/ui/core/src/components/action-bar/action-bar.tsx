/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import { For, type MaybeReactive, setAttr, Show, watch } from '../../dom/index.js';
import { held } from '../../state.js';
import { type ActionReader, type ActionSource, actionName, readAction } from '../action/action.js';
import { Button } from '../button/button.js';
import type { MenuItem } from '../context-menu/menu-level.js';
import { openMenu } from '../context-menu/open-menu.js';
import { Glyph } from '../icon/glyph.js';
import { lucideChevronDown } from '../icon/_generated/lucide/chevron-down.js';
import { lucideEllipsis } from '../icon/_generated/lucide/ellipsis.js';
import { classes } from './_generated/action-bar.module.css.js';
import { fitCompact, isCut } from './fit-compact.js';

export interface ActionBarProps {
  /** What the actions are of ("Actions on Chain A"). */
  label: string;
  /**
   * The actions, the first the most wanted: as a menu takes them (its `items`: a button that opens them), so one that
   * has no room here is the same row in "…". One of a command nobody registered takes no place.
   */
  actions: MaybeReactive<readonly MenuItem[]>;
  /** At most so many as buttons (default 3), the rest in "…". */
  max?: number;
  /** What is only ever in "…", after the rest; asked for as it opens. */
  more?: () => readonly MenuItem[];
  /** Reads the actions that name a command (action §2). */
  source?: ActionSource;
  /** What "…" is called (default "More"). */
  moreLabel?: string;
  class?: string;
}

/**
 * A thing's few actions in one line (styles §8.5), in an inspector's header: at most `max`, with their words while they
 * fit; short of room the words go first (an icon alone, its name its tip), then the last actions, into "…" with the
 * rest. It never wraps. Where every action must stay in sight, `ActionToolbar`.
 */
export function ActionBar(props: ActionBarProps) {
  const actions = held(props.actions, [] as readonly MenuItem[]);
  return (
    <div class={props.class ? `${classes.slot} ${props.class}` : classes.slot}>
      <Show when={actions}>{(items) => <Bar {...props} items={items} />}</Show>
    </div>
  );
}

interface Entry {
  readonly item: MenuItem;
  readonly reader: ActionReader;
}

function Bar(props: ActionBarProps & { items: readonly MenuItem[] }) {
  const { items, source, max = 3, more } = props;
  const entries: readonly Entry[] = items.map((item) => ({ item, reader: readAction(item, source) }));
  const sources = entries.flatMap((e) => e.reader.sources);
  const there = () => entries.filter((e) => e.reader.now());
  // the buttons, made again only as one comes or goes
  let last: readonly Entry[] = [];
  const shown = derive(sources, () => {
    const now = there().slice(0, max);
    if (now.length !== last.length || now.some((e, i) => e !== last[i])) last = now;
    return last;
  });
  let dropped = 0;
  const rest = () => there().slice(shown.value.length - dropped);
  const button = (e: Entry) => {
    const { item, reader } = e;
    const says = derive([...reader.sources], () => {
      const now = reader.now();
      return now ? actionName(now) : '';
    });
    const { items: menu } = item;
    const el = (
      <Button
        size="sm"
        // one that opens a menu runs nothing itself
        {...(menu
          ? {
              onClick: (ev: MouseEvent) =>
                openMenu({ below: ev.currentTarget as Element }, typeof menu === 'function' ? menu() : menu, {
                  ...(source ? { source } : {}),
                }),
              'aria-haspopup': 'menu' as const,
              'aria-expanded': false,
              reason: derive([...reader.sources], () => reader.now()?.reason),
              title: says,
              ...(reader.now()?.icon ? { icon: reader.now()!.icon } : {}),
            }
          : { action: reader })}
        aria-label={says}
        data-action={item.id}
        data-has-icon={derive([...reader.sources], () => (reader.now()?.icon ? '' : undefined))}
      >
        <span class={classes.words}>
          {derive([...reader.sources], () => reader.now()?.short ?? reader.now()?.label ?? '')}
        </span>
        {menu ? (
          <span class={classes.chevron}>
            <Glyph glyph={lucideChevronDown} />
          </span>
        ) : null}
      </Button>
    ) as HTMLElement;
    return el;
  };
  const moreButton = (
    <Button
      size="sm"
      icon={<Glyph glyph={lucideEllipsis} />}
      title={props.moreLabel ?? 'More'}
      aria-haspopup="menu"
      aria-expanded={false}
      data-action="more"
      onClick={(ev: MouseEvent) =>
        openMenu({ below: ev.currentTarget as Element }, [...rest().map((e) => e.item), ...(more?.() ?? [])], {
          ...(source ? { source } : {}),
        })
      }
    />
  ) as HTMLElement;
  const bar = (
    <div class={classes.bar} role="toolbar" aria-label={props.label}>
      <For each={shown} by={(e) => e.item.id}>
        {(e) => button(e)}
      </For>
      {moreButton}
    </div>
  ) as HTMLElement;
  const buttons = () =>
    [...bar.querySelectorAll<HTMLElement>(':scope > [data-action]')].filter((b) => b !== moreButton);
  const drop = (n: number) => {
    const all = buttons();
    if (n > all.length) return false;
    dropped = n;
    for (let i = 0; i < all.length; i++) all[i].hidden = i >= all.length - n;
    setAttr(moreButton, 'hidden', !more && !rest().length);
    return true;
  };
  const refit = fitCompact(bar, () => !isCut(bar), new State(false), drop);
  // again when what it shows changes (its words, an action that came or went), and when the room it has does
  watch(sources.length ? [shown, ...sources] : [shown], () => {
    drop(0);
    refit();
  });
  return bar;
}
