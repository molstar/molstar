/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { Legend as MolLegend } from '@molstar/core/util/legend';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { type Child, Show, setAttr, setClass, watch } from '../../dom/index.js';
import { state } from '../../state.js';
import { Icon } from '../../components/icon/icon.js';
import { classes } from './_generated/help.module.css.js';

/** What a param says about itself: a description and a legend (a color theme's table or scale). */
export interface ParamHelp {
  description?: string;
  legend?: MolLegend;
  /** The host's controls under them (a theme's Show on canvas): drawn while the help is open. */
  more?: () => Child;
}

/** Draws a legend in a row's help (`LegendView` of `components/legend/color-legend`, or the app's own). */
export type LegendDrawer = (props: { legend: MolLegend }) => Child;

/** A row's help from its host: of the row's value as a state, so the host may follow what else it reads. */
export type HostHelp = (value: ReadonlyState<any>) => ReadonlyState<ParamHelp | undefined>;

/**
 * A param's help for its current value: the host's (`host(value)`, the form's `help`) when it gives one, else its
 * `help(value)` when it has one (a color theme: the chosen theme's description and legend), else its own description
 * and legend; undefined when it has none. Two helps are one when their description, legend (by value) and `more` (by
 * identity) are: nothing is drawn again.
 */
export function helpOf(
  param: PD.Any,
  value: ReadonlyState<any>,
  host?: HostHelp,
  /** Whether a legend is drawn: without, a help with nothing else is none. */
  legends = true,
): ReadonlyState<ParamHelp | undefined> | undefined {
  const has = (h: ParamHelp | undefined) => (h && (h.description || (legends && h.legend) || h.more) ? h : undefined);
  const same = (a: ParamHelp | undefined, b: ParamHelp | undefined) =>
    a?.description === b?.description &&
    a?.more === b?.more &&
    (a?.legend === b?.legend || JSON.stringify(a?.legend) === JSON.stringify(b?.legend));
  if (host) return derive(host(value), has, same);
  if (param.help) {
    const help = param.help;
    return derive(
      value,
      (v) => {
        try {
          return has(help(v));
        } catch {
          return undefined;
        }
      },
      same,
    );
  }
  const own = has({ description: param.description, legend: param.legend });
  return own ? new State<ParamHelp | undefined>(own) : undefined;
}

/**
 * A row's label with its help: the label's text (the UI's own: it wraps, never cut, styles §2), and when there is help a
 * small ? after it (shown on the row's hover, or while open); the text opens the help too. The help itself goes under
 * the row (`block`), its text on the label column. `id` goes on the label's text (not the ?): the row's control is
 * labelled by it (`aria-labelledby`). `about` names the ? toggle by the label (the form's labels).
 */
export function withHelp(
  label: string,
  help: ReadonlyState<ParamHelp | undefined> | undefined,
  id: string,
  about: (label: string) => string,
  /** What draws a help's legend; none: no legend. */
  legend?: LegendDrawer,
): { head: Child; block: Child } {
  if (!help) {
    const head = (
      <span class={classes.text} id={id} data-tip-overflow="">
        {label}
      </span>
    );
    return { head, block: null };
  }
  const open = state(false);
  const has = derive(help, (h) => !!h);
  const text = (
    <span
      class={classes.text}
      id={id}
      data-tip-overflow=""
      onClick={(e) => {
        if (!has.value) return;
        e.stopPropagation();
        open.set(!open.value);
      }}
    >
      {label}
    </span>
  ) as HTMLElement;
  const head = (
    <>
      {text}
      <Show when={has}>
        {() => {
          const toggle = (
            <button
              type="button"
              class={classes.toggle}
              aria-label={about(label)}
              data-tip={about(label)}
              onClick={(e) => {
                e.stopPropagation();
                open.set(!open.value);
              }}
            >
              <Icon name="circle-help" />
            </button>
          ) as HTMLElement;
          watch([open], () => setAttr(toggle, 'aria-expanded', String(open.value)));
          return toggle;
        }}
      </Show>
    </>
  );
  watch([has], () => setAttr(text, 'data-help', has.value));
  return { head, block: <HelpBlock help={help} open={open} legend={legend} /> };
}

function HelpBlock(props: { help: ReadonlyState<ParamHelp | undefined>; open: State<boolean>; legend?: LegendDrawer }) {
  const drawn = (legend: MolLegend) => {
    const el = props.legend?.({ legend });
    // a table's entries sit on the form's two columns
    if (el instanceof Element && legend.kind === 'table-legend') setClass(el, classes.table, true);
    return el;
  };
  return (
    <Show when={props.open} reveal>
      {() => (
        <Show when={props.help}>
          {(h) => (
            <div class={classes.help}>
              {h.description ? <p class={classes.description}>{described(h.description)}</p> : null}
              {h.legend ? drawn(h.legend) : null}
              {h.more ? h.more() : null}
            </div>
          )}
        </Show>
      )}
    </Show>
  );
}

/** A description's `code` as code; the rest as text. */
function described(text: string): Child[] {
  return text
    .split(/(`[^`]+`)/)
    .map((part) =>
      part.startsWith('`') && part.endsWith('`') && part.length > 1 ? <code>{part.slice(1, -1)}</code> : part,
    );
}
