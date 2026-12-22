/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { Select, type SelectOption } from '../select/select.js';
import { type Child, type MaybeReactive, setAttr, watch } from '../../dom/index.js';
import { held } from '../../state.js';
import { Row, type RowFrame } from './row.js';
import { SeveralMark, SeveralText } from './slider.js';

export interface ChoiceRowProps extends RowFrame {
  label: string;
  options: readonly SelectOption[];
  /** The option in effect; undefined: none of them (the field is empty). */
  value: ReadonlyState<string | undefined>;
  onChange(value: string): void;
  /** The select's tooltip. */
  title?: string;
  /** After the label: the row's help (a `?` button). */
  help?: Child;
  /** The whole choice out. */
  disabled?: MaybeReactive<boolean | undefined>;
  /** Options that cannot be picked now, each with why (`Select`'s `disabled`). */
  unavailable?: Readonly<Record<string, string>>;
  /** The row stands for several values that differ (field §4): a dash in it, said; the first pick is for all. */
  several?: MaybeReactive<boolean | undefined>;
  /** What is said of several values; default "Several values". */
  severalText?: string;
  end?: Child;
}

/**
 * A choice in a labelled row (field §1): a select, which never wraps whatever the width, so a long set of choices or
 * long names keep the row one line.
 */
export function ChoiceRow(props: ChoiceRowProps) {
  const several = held(props.several, false);
  const select = (
    <Select
      size="sm"
      options={props.options}
      value={derive([props.value, several], (v, s) => (s ? '' : (v ?? '')))}
      placeholder={derive(several, (s) => (s ? SeveralMark : ''))}
      onChange={props.onChange}
      aria-label={props.label}
      title={props.title}
      disabled={props.unavailable}
    />
  ) as HTMLElement;
  const button = select.querySelector('button')!;
  watch([several], () => {
    setAttr(button, 'aria-description', several.value ? (props.severalText ?? SeveralText) : undefined);
  });
  if (props.disabled !== undefined) {
    const disabled = held(props.disabled, false);
    watch([disabled], () => void (button.disabled = !!disabled.value));
  }
  return (
    <Row
      head={
        props.help === undefined ? (
          props.label
        ) : (
          <>
            {props.label}
            {props.help}
          </>
        )
      }
      end={props.end}
      note={props.note}
      hidden={props.hidden}
      data={props.data}
      inset={props.inset}
    >
      {select}
    </Row>
  );
}
