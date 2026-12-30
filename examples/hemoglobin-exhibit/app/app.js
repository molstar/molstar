// How blood lets go of oxygen: hemoglobin in its two shapes, with oxygen and without, and what is different between them.

import { background, color, createMount, Parts, show, structure, tooltip, transform } from 'molstar';

const shapes = await (await fetch('./shapes.json')).json();
const $ = (id) => document.getElementById(id);

const Places = [
  { id: 'lungs', name: 'In the lungs', about: 'oxygen on', entry: '2dn1', shape: shapes.carrying },
  { id: 'muscle', name: 'In a working muscle', about: 'oxygen off', entry: '2dn2', shape: shapes.without },
];

const Views = [
  {
    id: 'whole',
    name: 'The whole molecule',
    number: (s) => [s.irons.toFixed(1), 'between the irons of the two darker chains'],
    lungs: 'There is plenty of oxygen here. Each of the four irons holds one O₂, and the molecule is drawn together.',
    muscle: `The oxygen has gone to the cells. One half of the molecule has turned by ${shapes.turn}° against the other.`,
  },
  {
    id: 'iron',
    name: 'One iron',
    number: (s) => [s.iron.toFixed(2), 'from the iron to the plane of its ring'],
    lungs: 'O₂ is bound to the iron, and the iron sits in the plane of its ring.',
    muscle:
      'With no oxygen the iron stands out of its ring, toward the part of the chain that holds it. The whole molecule follows this small step.',
  },
  {
    id: 'gap',
    name: 'The gap in the middle',
    number: (s) => [s.gap.toFixed(1), 'across the gap, between the two darker chains'],
    lungs: 'The two darker chains are close. There is no room between them.',
    muscle:
      'The gap is open. In your blood cells a small molecule, BPG, sits in it and holds it open, which helps the oxygen to stay off.',
  },
];

let place = Places[0];
let view = Views[0];

const Colors = {
  lungs: { light: '#ff9a86', dark: '#e8402e' },
  muscle: { light: '#c77a94', dark: '#96244c' },
};
const Oxygen = '#7fd8ff';
/** What the pointer finds, in a visitor's words. */
const Names = {
  HEM: 'A heme\nIts iron, in the middle, holds the oxygen',
  OXY: 'Oxygen, O₂',
};
const nameOf = ({ at }) => {
  if (!at) return null;
  if (Names[at.name]) return Names[at.name];
  return 'AC'.includes(at.chain) ? 'An α chain, one of two' : 'A β chain, one of two';
};

const Tips = 'chain B+D and resi 143+82+2';

function picture() {
  const { light, dark } = Colors[place.id];
  const { shape } = place;
  const isIron = view.id === 'iron';
  const one = 'chain B and resn HEM';
  return [
    background('#15090d'),
    tooltip(nameOf),
    structure(
      place.entry,
      // both in the place of the one without oxygen
      shape.matrix ? transform({ matrix: shape.matrix }) : null,
      show('cartoon', 'polymer', { color: light, opacity: isIron ? 0.25 : 1 }),
      color(dark, 'chain B+D and polymer'),
      show('sticks', 'resn HEM', { color: '#ffe3d6', size_factor: isIron ? 0.8 : 1.2 }),
      show('spacefill', 'resn HEM and name FE', { color: '#ffb547', size_factor: isIron ? 0.35 : 0.8 }),
      place.id === 'lungs' && show('spacefill', 'resn OXY', { color: Oxygen, size_factor: isIron ? 0.3 : 0.75 }),
      isIron ? show('sticks', 'chain B and resi 92 and sidechain', { color: dark, size_factor: 0.8 }) : null,
      view.id === 'gap' ? show('sticks', `${Tips} and sidechain`, { color: '#ffe3d6' }) : null,
    ),
  ];
}

const off = { name: 'off', params: {} };
const settings = { overrides: { device: { cameraHelper: { axes: off, scale: off } } } };
const mount = createMount([Parts], { config: { settings } });

function render() {
  document.body.dataset.place = place.id;
  for (const b of $('views').children) b.ariaPressed = b.dataset.id === view.id;
  for (const b of $('places').children) b.ariaPressed = b.dataset.id === place.id;
  const [number, of] = view.number(place.shape);
  $('said').innerHTML = `<strong>${number} <small>Å</small></strong><span>${of}</span><p>${view[place.id]}</p>`;
}

const buttons = (all) =>
  all.map(
    (o) => `<button type="button" data-id="${o.id}">${o.name}${o.about ? `<small>${o.about}</small>` : ''}</button>`,
  );
$('views').innerHTML = buttons(Views).join('');
$('places').innerHTML = buttons(Places).join('');
render();

const shown = mount('picture', picture(), { name: 'Hemoglobin, four chains with a heme each' });

/** Both shapes are seen from one place: what moves as the switch is pressed is the molecule. */
async function look(durationMs) {
  delete document.body.dataset.turned;
  const plugin = await shown.plugin;
  const { value: now } = await plugin.commands.run('camera.snapshot', {});
  const { target, from, up, height } = shapes.views[view.id];
  const { clientWidth, clientHeight } = $('picture');
  const tall = Math.max(height, (height * clientHeight) / clientWidth);
  const distance = tall / 2 / Math.tan((now.fov * Math.PI) / 360);
  const position = target.map((x, i) => x + from[i] * distance);
  await plugin.commands.run('camera.set', { camera: { position, target, up, radius: height * 0.7 }, durationMs });
}
new ResizeObserver(() => look(0)).observe($('picture'));
shown.ready.then(() => look(0));

// Turned by hand, both shapes are no longer seen from there: the way back shows itself
const turned = () => (document.body.dataset.turned = '');
$('picture').addEventListener('pointermove', (e) => e.buttons && turned());
$('picture').addEventListener('wheel', (e) => (e.ctrlKey || e.metaKey) && turned(), { passive: true });
$('back').onclick = () => look(600);

const pick = (all, set) => (e) => {
  const one = all.find((o) => o.id === e.target.closest('button')?.dataset.id);
  if (!one) return;
  set(one);
  render();
  shown.update(picture());
  look(600);
};
$('views').onclick = pick(Views, (v) => (view = v));
$('places').onclick = pick(Places, (p) => (place = p));
