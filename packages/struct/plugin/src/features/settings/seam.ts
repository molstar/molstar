/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The part of the plugin's command and feature shapes these features use, standing until the plugin's own
// (`StructCommand`, `StructFeature`, `StructFeatureContext`) land: each is structurally a subset of it, so the
// definitions here register unchanged.

import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { CommandEffect, CommandResult, CommandValues } from '@molstar/ui/commands/types';
import type { StructOrigin } from '../../security/codes.js';

/** A report to the log: `struct.<area>.<what>`. */
export interface FeatureIssue {
  readonly code: `struct.${string}`;
  readonly severity: 'info' | 'warning' | 'error';
  readonly message: string;
  readonly hint?: string;
  readonly source?: string;
}

/** A run's options, as a command's fourth argument. */
export interface FeatureRunOptions {
  readonly origin?: StructOrigin;
}

/** A command definition: a subset of `StructCommand`. */
export interface FeatureCommand<P extends object = object, R = unknown> {
  readonly id: string;
  readonly title: string;
  readonly category: string;
  readonly effect: CommandEffect;
  readonly safe?: boolean;
  readonly record?: boolean;
  params?(ctx: unknown, values: CommandValues): PD.Params;
  check?(args: P, ctx: unknown): string | undefined;
  run(
    args: P,
    ctx: unknown,
    signal: AbortSignal,
    options?: FeatureRunOptions,
  ): Promise<CommandResult & { data?: R; changed?: boolean }>;
}

/** A failure a command throws: its code is the run's `detail.code`. */
export class FeatureError extends Error {
  constructor(
    readonly code: `struct.${string}`,
    message: string,
    /** The field it is about and what it takes (EC-246). */
    readonly data?: { field?: string; allowed?: readonly string[] },
  ) {
    super(message);
    this.name = 'FeatureError';
  }
}
