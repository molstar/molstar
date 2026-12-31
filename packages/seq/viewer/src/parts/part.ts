/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { SeqExtension, SeqRegistryEntry } from '@molstar/seq-core/context';
import { SeqLanguageVersion } from '@molstar/seq-core/lang/version';

// Seq*'s own optional layer types and layouts as parts (_spec/composition.md "Composition", Parts): an extension's
// descriptor, so that `extensions` composes one and `viewer.extend` registers one late, with the built-ins' plain names
// (which `defineExtension` refuses to anybody else).

/** One part: the built-ins `registry` lists, under `seq-<name>`. */
export const builtInPart = (name: string, registry: readonly SeqRegistryEntry[]): SeqExtension => ({
  id: `seq-${name}`,
  version: SeqLanguageVersion,
  requires: SeqLanguageVersion,
  registry,
  // the language knows the built-ins' kinds: nothing to add to the tables past the entries
  defined: { compose: (tables) => tables },
});
