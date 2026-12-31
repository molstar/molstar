// What the lesson says, step by step. Every distance is measured in PDB 1CBS; the rest has its paper under it.

const cite = (href, text) => `<a href="${href}">${text}</a>`;
const Structure = cite('https://doi.org/10.1016/S0969-2126(94)00125-1', 'Kleywegt et al. 1994');
const Signal = cite('https://doi.org/10.1194/jlr.R030833', 'Al Tanoury et al. 2013');
const Carrier = cite('https://doi.org/10.1016/j.jmb.2006.08.059', 'Vaezeslami et al. 2006');
const Waters = cite('https://doi.org/10.1107/S0907444908032216', 'Vaezeslami et al. 2008');
const Numbers = cite('https://pmc.ncbi.nlm.nih.gov/articles/PMC7869897/', 'Tomlinson et al. 2021');
const File = cite('https://www.rcsb.org/structure/1CBS', 'PDB 1CBS');

/** From the acid's two oxygens to the nearest atom of each. */
export const Holders = [
  { name: 'Tyr 134', residue: 134, holds: '2.6 Å', place: '134th' },
  { name: 'Arg 132', residue: 132, holds: '2.7 Å', place: '2 before it' },
  { name: 'Arg 111', residue: 111, holds: 'through a water', place: '21 before that' },
];

export const Steps = [
  {
    id: 'carrier',
    name: 'The carrier',
    title: 'A box for an oily signal',
    words: `
      <p>Your cells turn vitamin A into <em>retinoic acid</em>, a signal that switches genes on. It hardly dissolves in
      water, so this small protein wraps it up and brings it to the nucleus.</p>
      <p>Turn it. Can you find the way out?</p>`,
    from: `${Signal}; ${Carrier}; ${Structure}`,
  },
  {
    id: 'pocket',
    name: 'The pocket',
    ask: 'What holds it in there?',
    title: 'Three residues hold one end',
    words: `<p>The end of <em>retinoic acid</em> carries a charge. Deep in the protein, three residues hold on to it.</p>`,
    says: (h) => h.holds,
    after: '<p>Point at one to find it in the picture.</p>',
    from: `${Structure}; distances measured in ${File}`,
  },
  // #region step
  {
    id: 'water',
    name: 'The water',
    ask: 'Through a water?',
    title: 'Arg 111 does not reach',
    words: `
      <p>It is too far from the <em>acid</em>. The red ball between them is a water, and it holds on to both.</p>
      <p>We look at the corner from above: 98°, close to a right angle.</p>`,
    from: `${Numbers}; angle measured in ${File}`,
  },
  // #endregion
  {
    id: 'chain',
    name: 'The chain',
    ask: 'Are the three neighbors?',
    title: 'Close in space, far in the chain',
    words: '<p>The chain of 137 residues folds back on itself, so that these three meet at the acid.</p>',
    says: (h) => h.place,
    after: '<p>Point at one: it lights up in the picture and in the chain below it.</p>',
    from: `${Structure}; ${File}. Other papers say 135, 133, 112: they count the first Met.`,
  },
  {
    id: 'question',
    name: 'Your turn',
    ask: 'My turn',
    title: 'Which one never touches the acid?',
    words: '<p>Click it in the picture.</p>',
    from: `${Structure}; ${Waters}; ${File}`,
  },
];

const touches = (name, far) => ({ text: `${name} touches the acid itself, ${far} away. Look for the water.` });
export const Answers = {
  134: touches('Tyr 134', '2.6 Å'),
  132: touches('Arg 132', '2.7 Å'),
  111: {
    right: true,
    text: `Arg 111 holds it through the water. And something holds the water: now you see Thr 54, 3.0 Å away on its
      other side.`,
  },
  309: { text: 'That is the water. Which residue is on its other side?' },
  200: { text: 'That is retinoic acid itself. Follow the dashed line from its end.' },
};
