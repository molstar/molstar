/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// DNATCO's Struct* shapes (the package's `_spec`): ids, the command args and what the stub reads of a structure; no
// engine code (the stub imports this module only).

import type { Ref } from '@molstar/struct-plugin';

export const DnatcoId = 'dnatco';

/** The sequence track of the steps' classes (plugin › Sequence › Tracks). */
export const NtcTrackId = 'dnatco.ntc';

/** The hover line of a nucleotide's step (plugin › Hover). */
export const NtcLabelId = 'dnatco.ntc';

/** The two NtC views: the confal pyramids and the NtC tube (v5's representations, each with its color theme). */
export type NtcKind = 'pyramids' | 'tube';

/** Each view's representation and color theme (the engine's names, v5's) and its component's label. */
export const NtcViews: Readonly<Record<NtcKind, { readonly name: string; readonly label: string }>> = {
  pyramids: { name: 'confal-pyramids', label: 'Confal Pyramids' },
  tube: { name: 'ntc-tube', label: 'NtC Tube' },
};

export const DnatcoCommandIds = {
  show: 'dnatco.show',
  hide: 'dnatco.hide',
} as const;

/** `dnatco.show`: a structure's NtC view (its nucleic acids' component, the view's representation and theme). */
export interface ShowArgs {
  readonly structure: Ref;
  /** Default `pyramids`. */
  readonly kind?: NtcKind;
  /** False hides it; default true. */
  readonly visible?: boolean;
}

export interface HideArgs {
  readonly structure: Ref;
  readonly kind?: NtcKind;
}

/** The mmCIF categories of DNATCO's NtC steps: a file carrying both is annotated (v5's `Dnatco.isApplicable`). */
export const NtcCategories = ['ndb_struct_ntc_step', 'ndb_struct_ntc_step_summary'] as const;

/** Whether a model's file carries the NtC steps (its mmCIF categories, read cheaply: no engine code). */
export function carriesNtcSteps(categories: readonly string[]): boolean {
  return NtcCategories.every((c) => categories.includes(c));
}
