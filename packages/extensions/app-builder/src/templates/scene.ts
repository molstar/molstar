/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The template of a scene saved from the viewer: the picture, the words beside it, a button for each view that was saved
// with it. The session is data, never read by hand; the script is short, and is where a person or an agent goes on.

import { DataLine, type MolstarSize, MolstarScripts } from './places.js';
import { escaped, type Source, sourceSpans } from './words.js';

export interface ScenePage {
  readonly title: string;
  readonly lead?: string;
  /** The session's address from the page. */
  readonly scene: string;
  readonly sources?: readonly Source[];
}

const Html = (version: string, { title, lead, sources = [] }: ScenePage, size?: MolstarSize) => `<!DOCTYPE html>
<html lang="en">
  <head>
    <meta charset="utf-8" />
    <meta name="viewport" content="width=device-width, initial-scale=1" />
    <title>${escaped(title)}</title>
    <link rel="icon" type="image/svg+xml" href="icon.svg" />
    <link rel="stylesheet" href="style.css" />
    ${
      size
        ? `<!-- The scene and the files it reads, then Mol*: no network is needed -->
    ${DataLine}
    <script defer src="${MolstarScripts[size]}"></script>
    <script defer src="app.js"></script>`
        : `<!-- 'molstar', for a page opened from a server as it is written; molstar-app pack puts Mol* in the package -->
    <script type="importmap">
      { "imports": { "molstar": "https://cdn.jsdelivr.net/npm/molstar@${version}/build/view/molstar-view.js" } }
    </script>
    <script type="module" src="app.js"></script>`
    }
  </head>
  <body>
    <header>
      <h1>${escaped(title)}</h1>
      ${lead ? `<p>${escaped(lead)}</p>` : '<!-- <p>What there is to see, in a sentence or two.</p> -->'}
    </header>
    <div class="stage">
      <div id="picture"></div>
      <nav id="views" aria-label="Views">
        <button type="button" id="back" hidden>Back to the start</button>
      </nav>
    </div>
    <footer>${sourceSpans(sources)}
      <span>Drawn with <a href="https://molstar.org">Mol*</a></span>
    </footer>
  </body>
</html>
`;

const App = (
  scene: string,
  isPacked: boolean,
) => `// The page around a scene that was saved from the viewer. Its words are in index.html, its look in style.css.

${isPacked ? 'const { createMount, SavedSession } = molstar;' : "import { createMount, SavedSession } from 'molstar';"}

const $ = (id) => document.getElementById(id);

// (without Mol*'s axes and scale bar)
const off = { name: 'off', params: {} };
const settings = { overrides: { device: { cameraHelper: { axes: off, scale: off } } } };
const mount = createMount([SavedSession], { config: { settings } });

const view = mount('picture', { session: ${JSON.stringify(scene)} }, { name: document.title });

/** Runs a command of Mol*, in the scene as it is: \`await view.describe({ can: true })\` lists them, \`{ can: 'focus.set' }\` tells what one takes; \`npx @molstar/app-cli find …\` looks for one by what you need. */
async function run(command, args = {}) {
  const plugin = await view.plugin;
  const done = await plugin?.commands.run(command, args);
  // (a command that could not says so here, it does not throw)
  if (done && !done.ok) console.error(\`\${command}: \${done.message}\`);
  return done;
}

/** Where the picture starts. */
let start;
const goTo = (camera) => run('camera.set', { camera, durationMs: 600 });

view.ready.then(async ({ ok, issues }) => {
  if (!ok) console.warn(issues);
  const plugin = await view.plugin;
  if (!plugin) return;
  start = (await run('camera.snapshot')).value;
  // a button for each view that was saved with the scene
  for (const { name, camera } of plugin.models.savedViews.value) {
    const button = document.createElement('button');
    button.type = 'button';
    button.textContent = name;
    button.onclick = () => {
      goTo(camera);
      $('back').hidden = false;
    };
    $('back').before(button);
  }
});

// The way back, once the reader has gone anywhere
const left = () => ($('back').hidden = !start);
$('picture').addEventListener('pointerdown', left);
$('picture').addEventListener('wheel', (e) => (e.ctrlKey || e.metaKey) && left(), { passive: true });
$('back').onclick = () => {
  goTo(start);
  $('back').hidden = true;
};

// To go on from here: a button of your own that goes to a residue, in the numbers of the paper
//   button.onclick = () => run('camera.frame', { target: 'chain A and resi 57' });
// Sticks (balls and sticks, in its words) around a place, to be taken away again:
//   const { value } = await run('component.add', { target: 'resn CYS', label: 'Cysteines' });
//   await run('representation.set', { target: 'resn CYS', type: 'ball-and-stick' });
//   await run('component.set-visibility', { ref: value.ref, visible: false });
// Closer than a frame goes, which shows all of its place (0.6: at that part of the way):
//   await run('camera.frame', { target: 'resn CYS', durationMs: 0 });
//   const { value: c } = await run('camera.snapshot');
//   goTo({ ...c, position: c.position.map((v, i) => c.target[i] + (v - c.target[i]) * 0.6) });
`;

const Style = `/* The look: change the colors and the font here first. */
:root {
  color-scheme: light dark;
  --ground: light-dark(#f4f5f7, #13161b);
  --ink: light-dark(#1b2028, #eaedf1);
  --dim: light-dark(#5a6472, #a0aab8);
  --line: light-dark(#d9dde4, #2c333d);
  --accent: light-dark(#3454c5, #93aaff);
  font: 17px/1.5 "Avenir Next", "Segoe UI", Roboto, system-ui, sans-serif;
}
* {
  box-sizing: border-box;
}
body {
  margin: 0;
  min-height: 100vh;
  min-height: 100dvh;
  display: flex;
  flex-direction: column;
  background: var(--ground);
  color: var(--ink);
}
header {
  padding: 28px 32px 20px;
  display: flex;
  flex-wrap: wrap;
  align-items: baseline;
  gap: 4px 28px;
}
h1 {
  margin: 0;
  font-size: 32px;
  font-weight: 700;
  line-height: 1.15;
  letter-spacing: -0.02em;
  text-wrap: balance;
}
header p {
  margin: 0;
  max-width: 72ch;
  color: var(--dim);
  text-wrap: pretty;
}
.stage {
  position: relative;
  flex: 1;
  min-height: 480px;
  border-block: 1px solid var(--line);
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
#views {
  position: absolute;
  inset: auto 24px 24px;
  display: flex;
  flex-wrap: wrap;
  justify-content: center;
  gap: 8px;
  pointer-events: none;
}
#views button {
  padding: 10px 16px;
  border: 1px solid var(--line);
  border-radius: 8px;
  background: var(--ground);
  color: var(--ink);
  font: inherit;
  font-weight: 600;
  cursor: pointer;
  pointer-events: auto;
}
#views button:hover {
  border-color: var(--accent);
  color: var(--accent);
}
#views #back {
  border-color: var(--ink);
  background: var(--ink);
  color: var(--ground);
}
#views button[hidden] {
  display: none;
}
footer {
  padding: 14px 32px 18px;
  display: flex;
  flex-wrap: wrap;
  gap: 2px 24px;
  color: var(--dim);
  font-size: 14px;
}
a {
  color: inherit;
}
a:focus-visible,
button:focus-visible {
  outline: 2px solid var(--accent);
  outline-offset: 3px;
}

/* A phone */
@media (max-width: 760px) {
  header {
    padding: 20px 20px 16px;
  }
  h1 {
    font-size: 27px;
  }
  #views {
    inset: auto 16px 16px;
  }
  footer {
    padding: 14px 20px 24px;
  }
}
`;

const Icon = `<!-- The page's icon in a browser's tab: swap it for your own. -->
<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 32 32">
  <rect width="32" height="32" rx="7" fill="#3454c5"/>
  <path d="M10 6c0 7 12 6 12 12s-12 3-12 8" fill="none" stroke="#fff" stroke-width="3" stroke-linecap="round"/>
  <circle cx="22" cy="9" r="3.5" fill="#ffd166"/>
</svg>
`;

/**
 * The page of a saved scene; `size`: as it is with its files beside it, that one of Mol*'s, by plain scripts that run
 * from a disk too.
 */
export const sceneTemplate = (version: string, page: ScenePage, size?: MolstarSize): Record<string, string> => ({
  'index.html': Html(version, page, size),
  'app.js': App(page.scene, !!size),
  'style.css': Style,
  'icon.svg': Icon,
});
