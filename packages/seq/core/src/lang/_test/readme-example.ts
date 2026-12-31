/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { createSeqSpec, theme } from '@molstar/seq-core/lang';
import { renderSvg } from '@molstar/seq-core/render/render-svg';

const b = createSeqSpec({ title: 'Hemoglobin' });
// the data: sequences, and what is known of them, each on the sequence it speaks of
const alpha = b.data.sequence('alpha', {
  alphabet: 'protein',
  letters: 'VLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHF',
});
const beta = b.data.sequence('beta', { alphabet: 'protein', letters: 'VHLTPEEKSAVTALWGKVNVDEVGGEALGRLLVVYPWTQRFFESF' });
const helices = b.data.ranges('helices', { target: beta, rows: { start: [4, 19], end: [18, 34], label: ['A', 'B'] } });
// two chains on one axis: a complex, its units one after another
const dimer = b.data.complex('dimer', {}, (complex) => {
  complex.unit('A', { of: alpha, label: 'Alpha' });
  complex.unit('B', { of: beta, label: 'Beta' });
});
// another sequence is on that axis too once a map says where, and with it all that is placed on it
const sickle = b.data.sequence('sickle', {
  alphabet: 'protein',
  letters: 'VHLTPVEKSAVTALWGKVNVDEVGGEALGRLLVVYPWTQRFFESF',
});
b.data.map('sickle-on-beta', { from: sickle, to: beta, method: 'offset', by: 0 });
const changed = b.data.ranges('changed', { target: sickle, rows: { start: [5], end: [6] } });

b.views.view('main', (view) => {
  const section = view.section('dimer', { of: dimer });
  section.track('letters', { label: 'Hemoglobin' }).layer('letters', { type: 'letters' });
  section.track('helices', { label: 'Helices' }).layer('helices', { type: 'ranges', data: helices });
  const variants = section.group('variants', { label: 'Variants' });
  // colored by where: the letters that are in a ranges node
  const color = theme.rules([theme.rule([theme.in(changed)], '#f28e2b')], '#eef1f5');
  variants.track('sickle', { label: 'Sickle cell' }).layer('letters', { type: 'letters', data: sickle, color });
});

export const spec = b.build(); // what `mountSequence('app', spec)` of `@molstar/seq-viewer` shows
export const { svg, issues } = await renderSvg(spec, { size: { width: 900, height: 'auto' } });
