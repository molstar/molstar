/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { CommandFormat, FormatCheck } from './types.js';

/**
 * A format's check, guarded (commands §2.2): one that throws reads as text the format does not take, with what it threw
 * as the message. Why: a format is the host's code, and every reader (typing, the tail, Enter, the run's last check)
 * must stay in a state the person can edit; a throw out of the run's check left the invocation running for good.
 */
export function checkFormat<Ctx>(format: CommandFormat<Ctx>, text: string, ctx: Ctx): FormatCheck {
  try {
    return format.check(text, ctx);
  } catch (e) {
    return { ok: false, message: e instanceof Error ? e.message : String(e) };
  }
}

/**
 * The format with its second control's value given to each call (commands §2.2): what the invocation reads a field
 * through, so every reader (choices, Enter, the run's last check) sees the control the person picked.
 */
export function withControl<Ctx>(format: CommandFormat<Ctx>, control: string | undefined): CommandFormat<Ctx> {
  if (control === undefined || !format.control) return format;
  return {
    ...(format.hint ? { hint: (ctx: Ctx) => format.hint!(ctx, control) } : {}),
    check: (text, ctx) => format.check(text, ctx, control),
    complete: (text, ctx) => format.complete(text, ctx, control),
    control: (text, ctx) => format.control!(text, ctx),
    ...(format.label ? { label: (value: string, ctx: Ctx) => format.label!(value, ctx) } : {}),
  };
}

/** How a format's value reads (commands §2.2): its `label`, guarded (a throw or none is the value). */
export function formatLabel<Ctx>(format: CommandFormat<Ctx> | undefined, value: string, ctx: Ctx): string | undefined {
  if (!format?.label) return undefined;
  try {
    return format.label(value, ctx) || undefined;
  } catch {
    return undefined;
  }
}
