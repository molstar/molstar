/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { Select, type SelectOption } from '../select/select.js';
import type { Child } from '../../dom/index.js';
import { Row, type RowFrame } from './row.js';

export interface ChoiceRowProps extends RowFrame {
  label: string;
  options: readonly SelectOption[];
  /** The option in effect; undefined: none of them (the field is empty). */
  value: ReadonlyState<string | undefined>;
  onChange(value: string): void;
  /** The select's tooltip. */
  title?: string;
  /** Options that cannot be picked now, each with why (`Select`'s). */
  disabled?: Readonly<Record<string, string>>;
  end?: Child;
}

/**
 * A choice in a labelled row (field §1): a select, which never wraps whatever the width, so a long set of choices or
 * long names keep the row one line.
 */
export function ChoiceRow(props: ChoiceRowProps) {
  return (
    <Row
      head={props.label}
      end={props.end}
      note={props.note}
      hidden={props.hidden}
      data={props.data}
      inset={props.inset}
    >
      <Select
        size="sm"
        options={props.options}
        value={derive(props.value, (v) => v ?? '')}
        onChange={props.onChange}
        aria-label={props.label}
        title={props.title}
        disabled={props.disabled}
      />
    </Row>
  );
}
