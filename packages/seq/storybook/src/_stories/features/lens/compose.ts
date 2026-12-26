/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { SeqCoreConfig } from '@molstar/seq-core/context';
import type { LensPicture, RenderConfigOverrides } from '@molstar/seq-core/render';
import { HeadersProvider } from '@molstar/seq-viewer/behaviors/headers';
import { viewerItem } from '@molstar/seq-viewer/config';
import { DefaultSeqViewerSpec } from '@molstar/seq-viewer/default-spec';
import type { LensValueOptions } from '@molstar/seq-viewer/lens';
import type { TrackCell, TrackReading } from '@molstar/seq-viewer/track-reading';
import type { SeqViewerSpec } from '@molstar/seq-viewer/viewer-spec';

// The lens stories' composition, DOM-free: the band's viewer, an application's own words for its tracks and its own
// picture. The stories and their headless twin call these.

/** A band: tracks edge to edge, no labels beside them. */
const BandRender: RenderConfigOverrides = { labelWidth: 0, labelGap: 0, inset: 4, trackGap: 2 };

export function bandSpec(picture?: LensPicture): SeqViewerSpec {
  const base = DefaultSeqViewerSpec();
  return {
    ...base,
    behaviors: base.behaviors.filter((b) => b.provider !== HeadersProvider),
    ...(picture ? { registry: [...(base.registry ?? []), { kind: 'lens-picture', picture }] } : {}),
    ui: { canvas: true },
    config: [
      [SeqCoreConfig.render, BandRender],
      [viewerItem('pointer.verticalWheel'), 'page'],
    ],
  };
}

const Residue: Readonly<Record<string, readonly [string, string]>> = {
  A: ['Ala', 'small'],
  R: ['Arg', 'basic'],
  N: ['Asn', 'polar'],
  D: ['Asp', 'acidic'],
  C: ['Cys', 'thiol'],
  Q: ['Gln', 'polar'],
  E: ['Glu', 'acidic'],
  G: ['Gly', 'small'],
  H: ['His', 'basic'],
  I: ['Ile', 'aliphatic'],
  L: ['Leu', 'aliphatic'],
  K: ['Lys', 'basic'],
  M: ['Met', 'sulfur'],
  F: ['Phe', 'aromatic'],
  P: ['Pro', 'cyclic'],
  S: ['Ser', 'polar'],
  T: ['Thr', 'polar'],
  W: ['Trp', 'aromatic'],
  Y: ['Tyr', 'aromatic'],
  V: ['Val', 'aliphatic'],
};

/** The place in an item: `4/12`. */
const along = ({ item, position }: TrackReading) =>
  item ? `${position - item.start + 1}/${item.end - item.start}` : undefined;

const cells: Readonly<Record<string, TrackCell>> = {
  letters: (r) =>
    r.letter && Residue[r.letter] ? { text: Residue[r.letter][0], note: Residue[r.letter][1] } : undefined,
  secondary: (r) => (r.item ? { text: r.item.label.startsWith('H') ? 'Helix' : 'Strand', note: along(r) } : 'Loop'),
  domains: (r) => r.item && { text: r.item.label, note: along(r) },
  exposure: (r) =>
    r.value === undefined
      ? undefined
      : { text: `${Math.round(r.value * 100)} %`, note: r.value > 0.4 ? 'exposed' : 'buried', meter: r.value },
};

/** An application's own words, a line a track. */
export const OwnValues: LensValueOptions = { width: 124, cells };

/** An application's own picture: the letters large and one value, whatever track is pointed at. */
export const LettersPicture: LensPicture = {
  name: 'example:letters',
  picture: (c) => {
    const exposure = c.tracks.find((t) => t.address.endsWith('/exposure'));
    return {
      tracks: [
        {
          kind: 'track',
          id: 'letters',
          params: { label: '', height: 28 },
          children: [{ kind: 'layer', id: 'letters', params: { type: 'letters' } }],
        },
        ...(exposure ? [exposure.node] : []),
        {
          kind: 'track',
          id: 'ruler',
          params: { label: '', height: 20 },
          children: [{ kind: 'layer', id: 'ruler', params: { type: 'ruler' } }],
        },
      ],
    };
  },
};
