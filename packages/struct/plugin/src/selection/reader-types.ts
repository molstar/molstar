/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Ref, ResolvedTarget, Target } from './types.js';

// The reader's forms that its parts share (`reader.ts` exports them).

/** What resolution reads beside the scene: the live selection and focus, by structure (their models'). */
export interface LiveSources {
  selectionLoci?(ref: Ref): StructureElement.Loci | undefined;
  focusTarget?(): Target | undefined;
  selectionTarget?(): Target;
  /** Why the live selection has no atoms in words, when it holds parts of other kinds ("Select atoms first: …"). */
  selectionNoAtoms?(): string | undefined;
  /** The selection saved by a name, in any case unless `exact`. */
  named?(name: string, exact?: boolean): Target | undefined;
}

/** A target resolved to the engine's atoms, per structure (internal: the features' form). */
export interface LociResolution {
  readonly target: Target;
  readonly key: string;
  readonly rule: ResolvedTarget['rule'];
  /** Each structure in scope with its atoms (empty ones too). */
  readonly loci: ReadonlyMap<Ref, StructureElement.Loci>;
}
