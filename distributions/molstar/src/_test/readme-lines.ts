/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The lines of the README and the docs, as they are there (`entry.test.ts` checks it), type-checked by
// `pnpm -C distributions/molstar run typecheck:test`. Never run.

import {
  color,
  createMount,
  definePart,
  features,
  label,
  MolViewSpec,
  mount,
  mountSequence,
  Parts,
  type SequenceView,
  show,
  structure,
  superpose,
  translate,
  type View,
} from '../index.js';

export async function firstPage() {
  const view = mount(
    'app',
    structure(
      '1cbs',
      show('cartoon', 'polymer'),
      show('sticks', 'ligand'),
      color('gold', 'ligand'),
      label('Retinoic acid', 'ligand'),
    ),
  );

  // what is shown, or what went wrong and what to write instead
  const { ok, issues } = await view.ready;
  if (!ok) console.warn(issues);

  view.update(structure('4hhb', show('cartoon', 'polymer')));
  view.on('click', (e) => e.at);

  mount('app', structure('1cbs', show('cartoon', 'polymer'), show('sticks', 'ligand')));
}

export async function ownMount() {
  const { Tools, Measurement } = await features();
  const own = createMount([Parts, MolViewSpec], { features: [Tools, Measurement] });
  own('app', structure('1cbs'));
  own('app', 'https://example.org/scene.mvsj');
  createMount([Parts], { features: [features().then((f) => [f.Tools, f.Measurement])] })('app', structure('1cbs'));
  // @ts-expect-error a number is no scene of either
  own('app', 5);
  // @ts-expect-error of parts alone, a document is none
  createMount([Parts])('app', 'scene.mvsj');
  // @ts-expect-error a function, not called
  createMount([Parts], { features });
  // @ts-expect-error all of the module: name those meant
  createMount([Parts], { features: [await features()] });
}

export function sequences(): SequenceView {
  const view = mount('app', structure('1cbs'));
  mountSequence('letters', view);
  mountSequence('own', 'MPNFSGNWKIIRSENFEELLK');
  mountSequence('letters', 'MPNFSGNWKIIRSENFEELLK');
  // @ts-expect-error a part: mounted first
  mountSequence('letters', structure('1cbs'));
  return mountSequence('letters', view);
}

// (what a page writes that is right, by the packages' own types: the ones beside the module are checked by the build)
export async function rightLines() {
  const box = definePart({
    name: 'box',
    make: async ({ run }, radius) => {
      await run('focus.set', { target: 'ligand', radius });
    },
  });
  const plain = definePart({ name: 'plain', make: async ({ run }) => void (await run('camera.reset')) });
  const typed = definePart<number>({ name: 'typed', make: (_, radius) => String(radius.toFixed(1)) });
  const by = [40, 0, 0];
  const view: View = mount('app', structure('1cbs', box(4), plain(), typed(4), show('ball-and-stick', 'ligand')));
  view.update(
    structure(
      '1cbr',
      superpose((r) => label(r.text, 'polymer')),
      translate(by),
    ),
  );
  view.on('click', async (e) => {
    if (e.at) (await view.plugin)?.commands.run('focus.set', { target: e.at });
  });
  const { DefaultStructPluginSpec } = await features();
  createMount([Parts], { features: DefaultStructPluginSpec().features });
  // @ts-expect-error of a text, its format
  structure({ data: 'ATOM' });
  // @ts-expect-error beside it, not in it
  structure('1cbs', structure('1cbr'));
  // @ts-expect-error a number is its value
  typed('4');
}
