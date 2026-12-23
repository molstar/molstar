/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Child, MaybeReactive } from '../../dom/index.js';
import { classes } from './_generated/field.module.css.js';
import { dataAttributes } from './row.js';
import { CutText } from '../cut-text/cut-text.js';

/**
 * Facts, read and not set (field §1): `FactRow`s on a form's columns, so a list of them lines up with the fields of a
 * form. A description list (`dl`): a reader says each value with its name.
 */
export function FactList(props: { children: Child; label?: string; data?: Readonly<Record<string, string>> }) {
  return (
    <dl class={`${classes.group} ${classes.facts}`} aria-label={props.label} {...dataAttributes(props.data)}>
      {props.children}
    </dl>
  );
}

/** One fact of a `FactList`: its name on the label column, its value beside it, cut with its whole text in the tooltip. */
export function FactRow(props: {
  label: string;
  value: Child;
  hidden?: MaybeReactive<boolean>;
  data?: Readonly<Record<string, string>>;
}) {
  return (
    <div class={classes.row} hidden={props.hidden} {...dataAttributes(props.data)}>
      <dt class={classes.label}>
        <CutText text={props.label} />
      </dt>
      <dd class={classes.fact}>
        <CutText text={props.value} />
      </dd>
    </div>
  );
}
