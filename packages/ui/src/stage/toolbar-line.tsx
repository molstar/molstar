/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, isState, type ReadonlyState, State } from '@molstar/core/reactive';
import type { IconRef } from '../components/icon/icon.js';
import { Toolbar, type ToolbarItem, type ToolbarMenuRow } from '../components/toolbar/toolbar.js';
import { type Child, For, Show } from '../dom/index.js';
import { classes } from './_generated/toolbar-line.module.css.js';
import { ToolChip, type ToolChipProps } from './stage.js';
import type { StageModel } from './stage-model.js';

// The toolbar line (stage §3.2): one line over the content, in the stage's `toolbar` slot. Its segments in one order:
// the chip, the tools (a toggle group), the options, the view; an empty segment is not drawn, and nothing is drawn while
// the app gives no items.

/** A tool of the line: a toggle of the tool group, the active one pressed. */
export interface ToolbarLineTool {
  readonly id: string;
  readonly icon: IconRef;
  /** Its name and tooltip. */
  readonly title: string;
  /** Why it cannot run now: greyed with this as its reason (still in the arrows' order); none, it can. */
  readonly refused?: string | ReadonlyState<string | undefined>;
}

/** A field of the options segment (the active tool's, or the app's while no tool is on). */
export interface ToolbarLineOption {
  readonly id: string;
  /** Its width on the line (px), declared: the fit reads it, never measures it. */
  readonly width: number;
  /** The field on the line. */
  readonly view: () => Child;
  /** The field as a menu row, under the segment's ⋯ and in the one menu (built as the menu opens). */
  readonly row: () => ToolbarMenuRow;
}

/** The line's own text (English by default, `DefaultToolbarLineLabels`). */
export interface ToolbarLineLabels {
  /** The tool group's accessible name. */
  tools: string;
  /** The options segment's accessible name. */
  options: string;
  /** The view segment's accessible name. */
  view: string;
}

export const DefaultToolbarLineLabels: ToolbarLineLabels = {
  tools: 'Tools',
  options: 'Options',
  view: 'View',
};

type Items<T> = readonly T[] | ReadonlyState<readonly T[]>;

export interface ToolbarLineProps {
  /** The stage it sits on (its `compact`). */
  stage: StageModel;
  /** The tool segment: the app's tools as a toggle group. */
  tools?: Items<ToolbarLineTool>;
  /** The active tool's id (pressed); none: no tool is on. */
  tool?: ReadonlyState<string | undefined>;
  /** A tool chosen. */
  onTool?(id: string): void;
  /** The options segment's fields. */
  options?: Items<ToolbarLineOption>;
  /** The view segment at the end: buttons, toggles and menus (`components/toolbar`'s items). */
  view?: Items<ToolbarItem>;
  /** The active tool's chip (§3.3), first on the line while a tool is on; never cut. */
  chip?: ToolChipProps;
  labels?: Partial<ToolbarLineLabels>;
}

const stateOf = <T,>(v: Items<T> | undefined): ReadonlyState<readonly T[]> =>
  v === undefined
    ? new State<readonly T[]>([])
    : isState(v)
      ? (v as ReadonlyState<readonly T[]>)
      : new State(v as readonly T[]);

/**
 * The toolbar line (stage §3.2), for a stage's `toolbar` slot: the chip, the tool group, the options and the view, in
 * that order, each a raised segment 36 px high; an empty segment is not drawn, and nothing at all while there is no
 * item (the chrome under the line then takes its room back).
 */
export function ToolbarLine(props: ToolbarLineProps) {
  const labels = { ...DefaultToolbarLineLabels, ...props.labels };
  const tools = stateOf(props.tools);
  const options = stateOf(props.options);
  const view = stateOf(props.view);
  const active = props.tool ?? new State<string | undefined>(undefined);
  const chipOn = props.chip ? derive(props.chip.tool, (t) => t !== undefined) : new State(false);

  const toolItems = derive(tools, (list) =>
    list.map(
      (t): ToolbarItem => ({
        id: t.id,
        icon: t.icon,
        title: t.title,
        pressed: derive(active, (a) => a === t.id),
        ...(t.refused === undefined
          ? {}
          : { disabled: isState(t.refused) ? derive(t.refused, (r) => r ?? false) : t.refused }),
        run: () => props.onTool?.(t.id),
      }),
    ),
  );
  const anything = derive(
    [tools, options, view, chipOn],
    (t, o, v, c) => t.length > 0 || o.length > 0 || v.length > 0 || c,
  );

  return (
    <Show when={anything}>
      {() => (
        <div class={classes.line} data-msui-toolbar-line="">
          {props.chip ? (
            <Show when={chipOn}>
              {() => (
                <div class={`${classes.segment} ${classes.chip}`} data-line-segment="chip">
                  <ToolChip {...(props.chip as ToolChipProps)} placement="line" />
                </div>
              )}
            </Show>
          ) : null}
          <Show when={derive(tools, (t) => t.length > 0)}>
            {() => (
              <div class={classes.segment} data-line-segment="tools">
                <Toolbar
                  groups={derive(toolItems, (items) => [{ id: 'tools', label: labels.tools, items }])}
                  elevated
                  aria-label={labels.tools}
                />
              </div>
            )}
          </Show>
          <Show when={derive(options, (o) => o.length > 0)}>
            {() => (
              <div
                class={`${classes.segment} ${classes.options}`}
                data-line-segment="options"
                role="group"
                aria-label={labels.options}
              >
                <For each={options} by={(o) => o.id}>
                  {(o) => (
                    <span class={classes.field} data-field={o.id} style={{ width: `${o.width}px` }}>
                      {o.view()}
                    </span>
                  )}
                </For>
              </div>
            )}
          </Show>
          <Show when={derive(view, (v) => v.length > 0)}>
            {() => (
              <div class={`${classes.segment} ${classes.view}`} data-line-segment="view">
                <Toolbar
                  groups={derive(view, (items) => [{ id: 'view', label: labels.view, items }])}
                  elevated
                  aria-label={labels.view}
                />
              </div>
            )}
          </Show>
        </div>
      )}
    </Show>
  );
}
