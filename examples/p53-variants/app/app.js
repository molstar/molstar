// Where p53 breaks: each position of its DNA-binding domain in a table, a plot and the structure, one selection in all.

import { background, color, createMount, focus, Parts, show, structure } from 'molstar';
import { drawPlot } from './plot.js';

const { positions, zinc, uniprot } = await (await fetch('./variants.json')).json();
const $ = (id) => document.getElementById(id);

const Names = { A: 'Ala', C: 'Cys', D: 'Asp', E: 'Glu', F: 'Phe', G: 'Gly', H: 'His', I: 'Ile', K: 'Lys', L: 'Leu',
  M: 'Met', N: 'Asn', P: 'Pro', Q: 'Gln', R: 'Arg', S: 'Ser', T: 'Thr', V: 'Val', W: 'Trp', Y: 'Tyr' }; // biome-ignore format: a table
const nameOf = (p) => `${p.name[0]}${p.name.slice(1).toLowerCase()} ${p.n}`;

// #region filters
const Filters = [
  { id: 'all', name: 'All positions', has: () => true },
  { id: 'families', name: 'In families', has: (p) => p.families },
  { id: 'dna', name: 'At the DNA', has: (p) => p.dna <= 4 },
  { id: 'zinc', name: 'Hold the zinc', has: (p) => zinc.includes(p.n) },
];
// #endregion

let filter = Filters[0];
let sort = { by: 'n', up: true };
let selected;

const dark = matchMedia('(prefers-color-scheme: dark)');
const css = (name) => getComputedStyle(document.documentElement).getPropertyValue(name).trim();
const residue = (...ps) => ({ chain: 'B', residues: ps.map((p) => p.n) });

const look = (name) => ({ color: css(name) });
const paint = (name, ps) => (ps.length ? color(css(name), residue(...ps)) : null);

/** A residue and what is within 4 Å of it: the entry once more, so that the colors above are not of its atoms. */
function closeUp(position) {
  const one = residue(position);
  const carbons = css(position.families ? '--families' : position.seen ? '--others' : '--rest');
  return structure(
    { entry: '1tup', ref: 'close-up' },
    show('sticks', { around: one, radius: 4 }, { carbons: css('--dna'), size_factor: 0.45 }),
    show('sticks', one, { carbons, size_factor: 0.8 }),
    focus({ around: one, radius: 5 }, { radius: 0 }),
  );
}

function picture() {
  const shown = positions.filter(filter.has);
  const families = shown.filter((p) => p.families);
  const others = shown.filter((p) => p.seen && !p.families);
  // #region picture
  return [
    background(css('--stage')),
    structure(
      '1tup',
      show('cartoon', 'chain B and polymer', look('--rest')),
      show('cartoon', 'chain E+F and polymer', look('--dna')),
      show('ball-and-stick', 'chain B and name ZN', look('--zinc')),
      paint('--others', others),
      paint('--families', families),
    ),
    selected && closeUp(selected),
  ];
  // #endregion
}

// Mol*'s axes and scale bar are left out: the page says its distances itself
const off = { name: 'off', params: {} };
const settings = { overrides: { device: { cameraHelper: { axes: off, scale: off } } } };
const mount = createMount([Parts], { config: { settings } });
const view = mount('picture', picture(), { name: 'p53 on its DNA, one of the three copies in PDB 1TUP' });

// #region one-selection
function select(position) {
  selected = position;
  render();
  view.update(picture());
}

view.on('click', ({ at }) => {
  select(at?.chain === 'B' ? positions.find((p) => p.n === at.residue) : undefined);
});
// #endregion

// #region back
/** Back to the whole picture, however the reader got away from it: a position picked, or a turn and a zoom by hand. */
async function showAll() {
  selected = undefined;
  render();
  await view.update(picture());
  // (one picked meanwhile keeps its close-up)
  if (!selected) (await view.plugin)?.commands.run('camera.reset', {});
}
$('all').onclick = showAll;
addEventListener('keydown', (e) => {
  if (e.key === 'Escape' && selected) showAll();
});
// #endregion

// #region point
async function point(position) {
  const plugin = await view.plugin;
  const target = position ? residue(position) : null;
  plugin?.commands.run('hover.set', { surface: 'table', target });
}
// #endregion

const plot = drawPlot($('plot'), positions, { select, point, nameOf });

function letters(p) {
  const one = (l) => `<span class="${p.families.includes(l) ? 'families' : ''}" title="${Names[l]}">${l}</span>`;
  return [...p.seen].map(one).join('') || '<small>none listed</small>';
}

function renderCard() {
  const p = selected;
  if (!p) {
    $('card').innerHTML = '<p class="hint">Pick a position in the table, the plot or the structure.</p>';
    return;
  }
  const role = zinc.includes(p.n) ? ', holds the zinc' : '';
  const said = (all) => [...all].map((l) => Names[l]).join(', ');
  const others = [...p.seen].filter((l) => !p.families.includes(l));
  $('card').innerHTML = `
    <button type="button" class="close" aria-label="Back to all of it">×</button>
    <h2>${nameOf(p)}</h2>
    <p>${p.dna.toFixed(1)} Å from the DNA${role}</p>
    <dl>
      ${p.families ? `<dt><i class="families"></i>In Li-Fraumeni families</dt><dd>${said(p.families)}</dd>` : ''}
      ${others.length ? `<dt><i class="others"></i>Seen elsewhere, mostly in tumors</dt><dd>${said(others)}</dd>` : ''}
      ${p.seen ? '' : '<dt>No change listed</dt>'}
    </dl>`;
  $('card').querySelector('.close').onclick = showAll;
}

function render() {
  const value = { n: (p) => p.n, dna: (p) => p.dna, seen: (p) => p.seen.length }[sort.by];
  const rows = positions.filter(filter.has).sort((a, b) => (value(a) - value(b)) * (sort.up ? 1 : -1) || a.n - b.n);
  const focused = document.activeElement?.closest('#rows tr')?.dataset.n;
  $('rows').innerHTML = rows.map((p) => `
    <tr data-n="${p.n}" class="${p === selected ? 'selected' : ''}">
      <th scope="row"><button type="button" aria-pressed="${p === selected}">${nameOf(p)}</button></th>
      <td>${p.dna.toFixed(1)} Å</td>
      <td class="letters">${letters(p)}</td>
    </tr>`).join(''); // biome-ignore format: as it is read
  const row = selected && $('rows').querySelector(`[data-n="${selected.n}"]`);
  if (row) {
    const list = $('rows').closest('.list');
    const top = row.offsetTop - list.scrollTop;
    if (top < 40 || top > list.clientHeight - row.offsetHeight) list.scrollTop = row.offsetTop - list.clientHeight / 2;
  }
  if (focused) $('rows').querySelector(`[data-n="${focused}"] button`)?.focus({ preventScroll: true });
  for (const b of $('filters').children) b.setAttribute('aria-pressed', b.dataset.id === filter.id);
  for (const b of document.querySelectorAll('thead button')) {
    b.parentElement.ariaSort = b.dataset.by === sort.by ? (sort.up ? 'ascending' : 'descending') : 'none';
  }
  plot.show(new Set(rows), selected);
  renderCard();
}

$('filters').innerHTML = Filters.map(
  (f) => `<button type="button" data-id="${f.id}">${f.name} <span>${positions.filter(f.has).length}</span></button>`,
).join('');
$('filters').onclick = (e) => {
  const id = e.target.closest('button')?.dataset.id;
  if (!id) return;
  filter = Filters.find((f) => f.id === id);
  if (selected && !filter.has(selected)) selected = undefined;
  document.querySelector('.list').scrollTop = 0;
  render();
  view.update(picture());
};
document.querySelector('thead').onclick = (e) => {
  const by = e.target.closest('button')?.dataset.by;
  if (!by) return;
  sort = { by, up: sort.by === by ? !sort.up : by !== 'seen' };
  render();
};

const positionOf = (e) => positions.find((p) => p.n === Number(e.target.closest('tr')?.dataset.n));
$('rows').onclick = (e) => select(positionOf(e));
$('rows').onpointerover = (e) => point(positionOf(e));
$('rows').onpointerleave = () => point(undefined);
dark.onchange = () => view.update(picture());

const changes = positions.reduce((n, p) => n + p.seen.length, 0);
$('lead').innerHTML = `p53 stops damaged cells from dividing, and it has to hold DNA to do it. Here are the
  ${changes.toLocaleString('en')} amino acid changes known in the part that holds it, and where each one sits.`;
$('sources').innerHTML = `
  <p>Changes: <a href="https://www.uniprot.org/uniprotkb/P04637/entry">UniProt P04637</a>, version ${uniprot.version}
  (CC BY 4.0). It lists which changes were seen, not how often.
  Structure: <a href="https://www.rcsb.org/structure/1TUP">PDB 1TUP</a>,
  <a href="https://doi.org/10.1126/science.8023157">Cho et al. 1994</a>; distances are measured in it, chain B, between
  the nearest atoms.</p>`;
render();
