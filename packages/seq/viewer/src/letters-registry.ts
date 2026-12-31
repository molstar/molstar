/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { SeqRegistryEntry } from '@molstar/seq-core/context';
import { TextLayout } from '@molstar/seq-core/render/layout/text';
import { TracksLayout } from '@molstar/seq-core/render/layout/tracks';
import { MoleculeLettersType } from '@molstar/seq-core/render/letters-molecule';
import { BuiltInNavigatorPictures } from '@molstar/seq-core/render/navigator-picture';
import { RangesType } from '@molstar/seq-core/render/ranges';
import { RulerType } from '@molstar/seq-core/render/ruler';
import { SecondaryType } from '@molstar/seq-core/render/secondary';
import { ValuesType } from '@molstar/seq-core/render/values';

/**
 * What a sequence with tracks draws with (_spec/composition.md "Composition", Parts): letters, a ruler, secondary
 * structure, ranges and values, in tracks or as text. The built-ins it leaves out are the parts of `parts/`.
 */
export const LettersRegistry: readonly SeqRegistryEntry[] = [
  ...[MoleculeLettersType, RulerType, SecondaryType, RangesType, ValuesType].map((type) => ({
    kind: 'layer-type' as const,
    type,
  })),
  ...[TracksLayout, TextLayout].map((layout) => ({ kind: 'layout' as const, layout })),
  ...Object.values(BuiltInNavigatorPictures).map((picture) => ({ kind: 'navigator-picture' as const, picture })),
];
