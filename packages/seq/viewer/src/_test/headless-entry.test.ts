/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import {
  BuiltInRenderRegistry,
  createSeqSpec,
  createSeqViewer,
  HoverProvider,
  SeqCoreConfig,
  SeqRuntime,
  type SeqViewer,
} from '../headless.js';

// The headless entry's render config (_spec/composition.md "Composition", Headless entry): a host composing Seq* headless
// sets the core's layout numbers through it, as the band of a structure viewer hides the label column.

/** A headless viewer as a host composes one, with the config pairs given. */
const make = (config: readonly (readonly [unknown, unknown])[] = []): SeqViewer =>
  createSeqViewer({
    registry: [{ kind: 'format-runtime', runtime: SeqRuntime }, ...BuiltInRenderRegistry],
    behaviors: [{ provider: HoverProvider }],
    config: config as never,
  });

describe('the headless entry', () => {
  it("exports the core's config items: `render`'s `labelWidth: 0, labelGap: 0` lays out no label column", async () => {
    const draw = async (v: SeqViewer) => {
      const b = createSeqSpec({ title: 'p' });
      const p = b.data.sequence('p', { alphabet: 'protein', letters: 'MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSP' });
      b.views.view('v', (vv) => {
        const s = vv.section('protein', { of: p });
        s.track('ruler', { label: 'Ruler' }).layer('ruler', { type: 'ruler' });
        s.track('letters', { label: 'Residues' }).layer('letters', { type: 'letters' });
      });
      await v.load(b.build());
      v.resize(600, 100);
      v.draw();
      const s = v.frame!.layout.sections[0];
      const { svg } = await v.renderSvg({ dpr: 1 });
      v.retire();
      return { x: s.tracks[1].box.x, labels: s.tracks.map((t) => t.labelText), svg };
    };
    const withColumn = await draw(make());
    const none = await draw(make([[SeqCoreConfig.render, { labelWidth: 0, labelGap: 0 }]]));
    expect(SeqCoreConfig.render.key).toBe('render');
    // the data starts where the column was: its box moved left by the column and its gap
    expect(none.x).toBeLessThan(withColumn.x - 50);
    expect(withColumn.svg).toContain('>Residues<');
    expect(none.svg).not.toContain('>Residues<');
    expect(none.svg).not.toContain('>Ruler<');
  });
});
