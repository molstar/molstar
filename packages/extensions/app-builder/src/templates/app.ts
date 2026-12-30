/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The template `app`: places in a protein, a list beside the picture. What the page says is in one file (`places.js`),
// how it works in another, how it looks in a third: a person's own app starts by changing the first.

import type { TemplateOptions } from './index.js';

const Html = (version: string) => `<!DOCTYPE html>
<html lang="en">
  <head>
    <meta charset="utf-8" />
    <meta name="viewport" content="width=device-width, initial-scale=1" />
    <title>How lysozyme opens bacteria</title>
    <link rel="icon" type="image/svg+xml" href="icon.svg" />
    <link rel="stylesheet" href="style.css" />
    <!-- 'molstar', for a page opened from a server as it is written; molstar-app pack puts Mol* in the package -->
    <script type="importmap">
      { "imports": { "molstar": "https://cdn.jsdelivr.net/npm/molstar@${version}/build/view/molstar-view.js" } }
    </script>
  </head>
  <body>
    <main>
      <h1 id="title"></h1>
      <p id="lead"></p>
      <ol id="places"></ol>
    </main>
    <div class="stage">
      <div id="picture"></div>
      <button type="button" id="back" hidden>Show all of it</button>
    </div>
    <footer id="sources"></footer>
    <script type="module" src="app.js"></script>
  </body>
</html>
`;

const Places = `// What the page says and shows. Change this first; app.js reads it.
// A place in words: 'resi 35+52', 'chain A and resi 1-20', 'ligand', 'resn HEM' (numbers as in the paper).

import { color, distance, label, show } from 'molstar';

export const title = 'How lysozyme opens bacteria';
export const lead =
  'It is in tears, in saliva and in the white of an egg, and it cuts the wall that holds a bacterium together. ' +
  'This is the one from a hen\\u2019s egg, 129 amino acids long.';

/** The structure: an entry of the PDB or AlphaFold DB, or a file of your own, { url: './my.cif' }. */
export const entry = '1hew';
/** What the picture is, for who cannot see it. */
export const name = 'Hen egg-white lysozyme with a chain of three sugars in its cleft';

/** The colors of the picture; the page's own are in style.css. */
export const colors = { protein: '#a9bcc6', sugar: '#e8a317', marked: '#c2410c' };

/** Of the labels in the picture: a height in \u00c5, and a color that reads in light and in dark. */
const words = { size: 1.2, color: '#c2410c' };

/** What is always there. */
export const scene = [show('cartoon', 'polymer', { color: colors.protein }), show('sticks', 'resn NAG', { carbons: colors.sugar, size_factor: 0.7 })];

/** Each place: its words, where the camera goes (\`at\`), the side it looks from (\`from\`) and what is drawn there beside the scene (\`parts\`). */
export const places = [
  {
    name: 'The cleft',
    text:
      'A groove runs across the molecule, and the wall\\u2019s long sugar chains lie in it. Here it holds three sugars, a piece ' +
      'too short to be cut at once.',
    at: 'resn NAG',
    from: [0.7, 0.5, 0.5],
    parts: [show('surface', 'polymer', { color: colors.protein, opacity: 0.45 })],
  },
  {
    name: 'The two that cut',
    text:
      'Glutamate 35 and aspartate 52 face each other across the groove, just past the three sugars. One gives a proton to ' +
      'the bond between two sugars, the other holds on to the half that stays.',
    at: 'resi 35+52',
    from: [0.77, 0.26, -0.58],
    parts: [
      show('sticks', 'resi 35+52', { carbons: colors.marked, size_factor: 0.7 }),
      label('Glu 35', 'resi 35 and name CG', words),
      label('Asp 52', 'resi 52 and name CB', words),
      distance('resi 35 and name OE1', 'resi 52 and name OD2', { ...words, size: 0.8 }),
    ],
  },
  {
    name: 'What holds the sugars',
    text: 'Tryptophans 62 and 63 and aspartate 101 hold the sugars at the rim of the groove, by hydrogen bonds.',
    at: 'resi 62+63+101 or resn NAG',
    from: [0.62, 0.69, -0.38],
    parts: [
      show('sticks', 'resi 62+63+101', { carbons: colors.marked, size_factor: 0.7 }),
      label('Trp 62', 'resi 62 and name CZ2', words),
      label('Trp 63', 'resi 63 and name N', words),
      label('Asp 101', 'resi 101 and name CB', words),
    ],
  },
  {
    name: 'Four ties of sulfur',
    text: 'Four bonds between pairs of cysteines tie the chain to itself. They help it to stay folded outside the cell.',
    at: 'polymer',
    parts: [color(colors.marked, 'resn CYS'), show('ball-and-stick', 'resn CYS and sidechain', { color: colors.marked, size_factor: 0.7 })],
  },
];

/** Where each fact is from: [what is said, the words of the link, its address]. */
export const sources = [
  ['Structure', 'PDB 1HEW', 'https://www.rcsb.org/structure/1HEW'],
  ['Cheetham et al. 1992', 'J. Mol. Biol.', 'https://doi.org/10.1016/0022-2836(92)90548-X'],
  ['How it cuts', 'Vocadlo et al. 2001', 'https://doi.org/10.1038/35090602'],
];
`;

const App = `// The page: a list of places, and the picture that goes to each. What it says is in places.js.

import { createMount, focus, MolViewSpec, Parts, structure } from 'molstar';
import { entry, lead, name, places, scene, sources, title } from './places.js';

const $ = (id) => document.getElementById(id);

// Mol*'s axes and scale bar are left out; without this line and with \`mount\` of 'molstar' they are there
const off = { name: 'off', params: {} };
const settings = { overrides: { device: { cameraHelper: { axes: off, scale: off } } } };
const mount = createMount([Parts, MolViewSpec], { config: { settings } });

/** The place shown; none: all of it. */
let shown;

function picture() {
  if (!shown) return structure(entry, scene);
  return structure(entry, scene, shown.parts, focus(shown.at, { radius: 0, from: shown.from }));
}

const view = mount('picture', picture(), { name });

async function go(place) {
  shown = place;
  render();
  const isDone = await view.update(picture());
  // (one picked meanwhile keeps its own)
  if (!place && !shown) (await view.plugin)?.commands.run('camera.reset', {});
  return isDone;
}

function render() {
  for (const [i, item] of [...$('places').children].entries()) {
    const isShown = places[i] === shown;
    item.querySelector('button').ariaExpanded = String(isShown);
    item.querySelector('p').hidden = !isShown;
  }
  $('back').hidden = !shown && !isTurned;
}

// The way back, whatever took the reader away: a place, a click on a residue, a turn or a zoom by hand
let isTurned = false;
function turned() {
  isTurned = true;
  render();
}
$('picture').addEventListener('pointerdown', turned);
$('picture').addEventListener('wheel', (e) => (e.ctrlKey || e.metaKey) && turned(), { passive: true });
function back() {
  isTurned = false;
  go(undefined);
}
$('back').onclick = back;
addEventListener('keydown', (e) => {
  if (e.key === 'Escape' && !$('back').hidden) back();
});

// The words
document.title = title;
$('title').textContent = title;
$('lead').textContent = lead;
$('places').append(
  ...places.map((place) => {
    const item = document.createElement('li');
    const button = document.createElement('button');
    button.type = 'button';
    button.textContent = place.name;
    button.onclick = () => (place === shown ? back() : go(place));
    const text = document.createElement('p');
    text.textContent = place.text;
    item.append(button, text);
    return item;
  }),
);
for (const [said, words, address] of sources) {
  const link = document.createElement('a');
  link.href = address;
  link.textContent = words;
  const item = document.createElement('span');
  item.append(said, ': ', link);
  $('sources').append(item);
}
render();

const { ok, issues } = await view.ready;
if (!ok) console.warn(issues);
`;

const Style = `/* The look: change the colors and the font here first. */
:root {
  color-scheme: light dark;
  --ground: light-dark(#eef2f3, #12181b);
  --panel: light-dark(#ffffff, #1b2327);
  --ink: light-dark(#17242a, #e9eff1);
  --dim: light-dark(#54666e, #9db0b8);
  --line: light-dark(#d5dee1, #2f3b41);
  --accent: light-dark(#c2410c, #ff9a5c);
  font: 17px/1.5 "Avenir Next", "Segoe UI", Roboto, system-ui, sans-serif;
}
* {
  box-sizing: border-box;
}
body {
  margin: 0;
  height: 100vh;
  height: 100dvh;
  display: grid;
  grid-template: minmax(0, 1fr) auto / minmax(320px, 420px) minmax(0, 1fr);
  background: var(--ground);
  color: var(--ink);
}
main {
  background: var(--panel);
  padding: 40px 32px 24px;
  overflow: auto;
}
h1 {
  margin: 0 0 14px;
  font-size: 34px;
  font-weight: 700;
  line-height: 1.1;
  letter-spacing: -0.02em;
  text-wrap: balance;
}
#lead {
  margin: 0 0 28px;
  color: var(--dim);
  text-wrap: pretty;
}
#places {
  margin: 0;
  padding: 0;
  list-style: none;
  border-top: 1px solid var(--line);
}
#places li {
  border-bottom: 1px solid var(--line);
}
#places button {
  width: 100%;
  padding: 14px 0;
  display: flex;
  justify-content: space-between;
  align-items: center;
  border: 0;
  background: none;
  color: inherit;
  font: inherit;
  font-weight: 600;
  text-align: left;
  cursor: pointer;
}
#places button::after {
  content: "";
  width: 9px;
  height: 9px;
  margin-right: 4px;
  border: solid var(--dim);
  border-width: 2px 2px 0 0;
  rotate: 45deg;
}
#places button:hover,
#places button[aria-expanded="true"] {
  color: var(--accent);
}
#places button[aria-expanded="true"]::after {
  border-color: var(--accent);
  rotate: 135deg;
}
#places p {
  margin: -4px 0 18px;
  text-wrap: pretty;
}
.stage {
  position: relative;
}
#picture {
  position: absolute;
  inset: 0;
}
.stage:has(#picture:empty)::before {
  content: "Loading the molecule";
  position: absolute;
  inset: 0;
  display: grid;
  place-items: center;
  color: var(--dim);
}
#back {
  position: absolute;
  right: 24px;
  bottom: 24px;
  padding: 11px 18px;
  border: 0;
  border-radius: 8px;
  background: var(--ink);
  color: var(--ground);
  font: inherit;
  font-weight: 600;
  cursor: pointer;
}
#back[hidden] {
  display: none;
}
button:focus-visible,
a:focus-visible {
  outline: 2px solid var(--accent);
  outline-offset: 3px;
}
footer {
  grid-column: 1 / -1;
  padding: 12px 32px;
  display: flex;
  flex-wrap: wrap;
  gap: 2px 24px;
  border-top: 1px solid var(--line);
  background: var(--panel);
  color: var(--dim);
  font-size: 14px;
}
footer a {
  color: inherit;
}

/* A phone: the picture first, and it stays as the list is read */
@media (max-width: 760px) {
  body {
    height: auto;
    display: block;
  }
  .stage {
    position: sticky;
    top: 0;
    z-index: 1;
    height: 44vh;
    background: var(--ground);
    border-bottom: 1px solid var(--line);
  }
  body {
    display: flex;
    flex-direction: column;
  }
  .stage {
    order: -1;
  }
  main {
    padding: 24px 20px;
    overflow: visible;
  }
  h1 {
    font-size: 29px;
  }
  #back {
    right: 16px;
    bottom: 16px;
  }
  footer {
    padding: 16px 20px 24px;
  }
}
`;

const Icon = `<!-- The page's icon in a browser's tab: swap it for your own. -->
<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 32 32">
  <path d="M16 16 29.4 9.2A15 15 0 1 0 29.4 22.8Z" fill="#5f7d8c"/>
  <circle cx="24.5" cy="16" r="4.5" fill="#e8a317"/>
</svg>
`;

export const appTemplate = ({ version }: TemplateOptions): Record<string, string> => ({
  'index.html': Html(version),
  'places.js': Places,
  'app.js': App,
  'style.css': Style,
  'icon.svg': Icon,
});
