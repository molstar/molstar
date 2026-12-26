/**
 * Copyright (c) 2024-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Adam Midlik <midlik@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { round } from '@molstar/core/util';
import type { MVSNode } from '@molstar/mvs-builder/tree/mvs/mvs-tree';

/** A measured value as its text: up to 2 decimals, or exactly `custom.molstar_label_digits`. */
export function measured(value: number, node: Pick<MVSNode<'primitive'>, 'custom'>): string {
  const digits = node.custom?.molstar_label_digits;
  const text = Number.isInteger(digits) && digits >= 0 && digits <= 6 ? value.toFixed(digits) : `${round(value, 2)}`;
  // (rounded to nothing it has no sign: "0°", never "-0°")
  return /^-0(\.0*)?$/.test(text) ? text.slice(1) : text;
}

/** What is written at a measurement: its value, or the document's own text around it or in its place. */
export const labelText = (template: unknown, name: 'distance' | 'angle', value: string) =>
  typeof template === 'string' ? template.replace(`{{${name}}}`, () => value) : value;
