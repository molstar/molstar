/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Field, Fields } from '../fields.js';
import type { FieldHint, FormOption } from '../flat-fields.js';

/** A field in test shorthand: a text, a string select (`options`), or a bounded number (`slider`). */
export interface TestField {
  id: string;
  label: string;
  before?: string;
  format?: string;
  options?: readonly FormOption[];
  optional?: boolean;
  slider?: { min: number; max: number; step?: number };
}

export function paramsOf(fields: readonly TestField[]): Fields {
  const params: Record<string, Field> = {};
  for (const f of fields) {
    const base = { label: f.label, ...(f.optional ? { optional: true } : {}) };
    params[f.id] = f.options
      ? { ...base, kind: 'select', defaultValue: f.options[0]?.value, options: f.options }
      : f.slider
        ? { ...base, ...f.slider, kind: 'number', defaultValue: f.slider.min }
        : { ...base, kind: 'text', defaultValue: '' };
  }
  return params;
}

export function hintsOf(fields: readonly TestField[]): Record<string, FieldHint> {
  const hints: Record<string, FieldHint> = {};
  for (const f of fields) {
    if (f.before || f.format)
      hints[f.id] = { ...(f.before ? { before: f.before } : {}), ...(f.format ? { format: f.format } : {}) };
  }
  return hints;
}

/** The command parts for fixed inline fields: `...inline([...], 'Apply')`. */
export function inline(fields: readonly TestField[], action: string) {
  return { params: () => paramsOf(fields), fields: hintsOf(fields), action };
}
