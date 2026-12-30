/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The map of needs in `molstar`'s README ("What to use for what") against what there is, both ways: a name on it exists,
// and what exists is on it or is left off below, with why (distributions/molstar/_spec/README.md, Map). So a new part,
// command or package cannot come in silence.

import fs from 'node:fs';
import path from 'node:path';
import { resolveExport } from './workspace/exports.mjs';

/** Left off the map: a name, or a start of names (`x*`), and why. */
export const Left = {
  // of `molstar-view.js`
  Parts: 'one of the kinds of scene `createMount` takes, said above the map',
  MolViewSpec: 'the same',
  SavedSession: 'the same',
  Sequence: 'in `mount` already',
  version: 'nobody looks for it by a need',
  // commands
  'annotation.*': "of files with annotations of their own: `scene.describe` and the file's words say them",
  'behavior.*': 'what the plugin does by itself: for who writes a feature',
  'camera.*': 'views by name and the rest of the camera; `focus` is what a page needs',
  'canvas.*': 'the rest of `canvas.set`',
  'contents.*': 'the rest of `contents.set-visibility`',
  'component.*': 'parts say components; the rest is for a panel',
  'data.*': 'other ways to the same files',
  'focus.*': 'the rest of `focus.set`',
  'highlight.*': 'the rest of `highlight.mark`',
  'history.*': 'the rest of undo',
  'hover.*': 'the rest of `hover.set`',
  'look.*': "the viewer's look, which a page says by `background` and `color`",
  'preset.*': "a person's saved looks",
  'representation.*': "one representation's settings, for a panel; a page says `show` again",
  'scene.*': "the Scene panel's",
  'selection.*': "a person's selection: a page says places",
  'sequence.*': "the sequence view's settings, for a panel",
  'session.*': 'the rest of `session.save` and `session.open`',
  'settings.*': "the viewer's settings",
  'snapshot.*': "a story's editor",
  'storage.*': 'what a viewer keeps between visits',
  'structure.*': 'the rest of one structure, for a panel',
  'animation.*': "the viewer's animations: `spin` is what a page needs",
  'audio.*': "a story's sound, played by the story",
  'clipping.*': 'the rest of `clipping.add`',
  'volume.*': 'the rest of one volume, for a panel',
  'measurement.*': 'parts say measurements; the rest is for a panel',
  'move.*': 'the rest of `move.start`',
  'pae.*': "the error matrix's plot: the map names its package",
  'particles.*': 'cryo-ET particle lists: rare in a page, the docs have them',
  'shape.*': 'geometry files, for a panel',
  'state.*': "the engine's own tree: for who writes a feature",
  'superposition.*': 'the rest of `superpose`',
  'tool.*': 'what a press does, for who writes a tool',
  'trajectory.*': 'the rest of `trajectory.play`',
  // packages
  '@molstar/core': 'below the others: for who writes a package',
  '@molstar/graphics': 'below the others: a renderer, not a molecule',
  '@molstar/engine': "below Struct*: `@molstar/struct-plugin` is a page's",
  '@molstar/struct-plugin': 'here by `features()` and `view.plugin`',
  '@molstar/struct-query-language': 'here by `MolScriptBuilder` and the texts',
  '@molstar/parts-extension': 'here: the parts',
  '@molstar/mvs': 'here: MolViewSpec',
  '@molstar/mvs-builder': 'here: `createMVSBuilder`',
  '@molstar/ui': "for a viewer's panels, not a molecule",
  '@molstar/viewer-v5': "5.x's viewer: the README's last table",
  '@molstar/viewer-v5-api': 'the same',
  '@molstar/plugin-ui-v5': 'the same',
  '@molstar/cifschema-cli': 'for who works on Mol*',
  '@molstar/*-server': 'servers to run, not for a page',
  '@molstar/common-server': 'shared by them',
  '@molstar/alpha-orbitals-extension': 'no entry for this plugin yet',
  '@molstar/interactions-extension': 'no entry for this plugin yet',
  '@molstar/backgrounds-extension': 'a look of its own, found by its name',
  '@molstar/shader-backgrounds-extension': 'the same',
  '@molstar/screen-effects-extension': 'the same',
  '@molstar/app-builder-extension': 'what `@molstar/app-cli` is made of',
  '@molstar/bond-orders-extension': 'a special case of bonds',
  '@molstar/debug-helpers-extension': 'for who works on Mol*',
  '@molstar/g3d-extension': 'a rare format, which an error names it for',
  '@molstar/kinemage-extension': 'the same',
  '@molstar/meshes-extension': 'for the entries of one archive',
  '@molstar/volseg-api-extension': 'the same',
  '@molstar/volumes-and-segmentations-extension': 'the same',
  '@molstar/zenodo-extension': 'the same',
  '@molstar/volume-tools-extension': 'masks: rare in a page',
  '@molstar/json-cif-extension': 'editing small molecules: rare in a page',
  '@molstar/model-export-extension': "the classic viewer's `export.models`",
  '@molstar/wwpdb-extension': 'component dictionaries: rare in a page',
};

/** The declarations of the types' text: the calls (each one's overloads together) and the types, by name. */
function readTypes(text) {
  const calls = new Map();
  const declared = new Map();
  // (a comment's words are no options)
  for (const d of text.replace(/\/\*[^]*?\*\//g, '').split(/\n(?=(?:export |declare |interface |type ))/)) {
    const [, kind, name] = /^(?:export )?(?:declare )?(function|interface|type|const) (\w+)/m.exec(d) ?? [];
    if (kind)
      (kind === 'function' || kind === 'const' ? calls : declared).set(
        name,
        `${(kind === 'function' && calls.get(name)) || ''}\n${d}`,
      );
  }
  return { calls, declared };
}

/** Of each area left off (`x.*`), the commands that were looked at: a new one is, too. */
export const Known = {
  annotation: 'apply list',
  behavior: 'list params register reset set-enabled unregister update',
  camera: 'back frame orient reset reset-axes save-view set set-projection snapshot spin',
  canvas: 'set-shown-background set-shown-look',
  component: 'add list modify remove rename reset-transform transform',
  contents: 'get',
  data: 'download load-data load-mvs load-svs load-url run-action',
  focus: 'again clear entries escape history keep leave toggle',
  highlight: 'clear set',
  history: 'go redo',
  hover: 'clear shift',
  look: 'get reset set load-themes',
  pae: 'fetch set-strips show',
  preset: 'remove-saved save-current',
  representation:
    'add-layer clear-layers follow-look hide move-layer remove remove-layer set-palette set-visibility show update update-layer set-legend wiggle',
  scene: 'describe pick read-node set-visibility',
  selection:
    'add all apply-named around clear expand extend invert move-addition previous remove remove-addition remove-named restore save-named set set-granularity set-mode toggle',
  sequence:
    'add-track edit fit follow remove-track set-chains set-colors set-everything set-kinds set-legend set-lens set-numbering set-style set-tracks show',
  session: 'clear keep-light upload',
  settings: 'get set',
  snapshot:
    'add add-frame apply clear edit-transition follow-link frame-back frame-forward move play-transition previous remove rename restore-removed retake seek set-camera-transition set-description set-duration set-image set-key set-transition stop toggle-play',
  storage: 'clear forget list',
  structure:
    'apply-hierarchy apply-preset compute-properties list-properties remove remove-unit-cell reset-transform set-bonds transform update-unit-cell apply-preset.atomic-detail apply-preset.auto apply-preset.auto-lod apply-preset.coarse-surface apply-preset.empty apply-preset.illustrative apply-preset.mesoscale apply-preset.molecular-surface apply-preset.polymer-and-ligand apply-preset.polymer-cartoon apply-preset.protein-and-nucleic apply-style apply-style.default apply-style.illustrative apply-style.stylized bounding-box explode theme-strength unwind',
  animation: 'play stop',
  audio: 'close open pause play seek stop toggle',
  clipping:
    'apply cancel-drag clear get-settings handles keep-whole list release remove representations settings show-cut update',
  measurement:
    'add add-angle add-dihedral add-distance add-label add-orientation add-plane cancel list pick remove set-options set-visibility tool',
  move: 'cancel-drag closest end list nudge pose reset set',
  particles:
    'add-representation focus list play read-list remove reset-transform set-frame set-options set-representation set-source set-targets set-tiles set-unit-cell set-visibility stop stream-tiles transform',
  shape: 'remove reset-transform set-visibility transform update',
  state: 'applicable apply get read-params remove run-action set-collapsed set-visibility update',
  superposition: 'by-atoms by-database by-ligands list measure remove',
  tool: 'clear escape pick set',
  trajectory: 'get set-options set-periodic stop',
  volume:
    'add-representation boxify-streaming color-from get-streaming list remove set-representation set-visibility transform',
};

const Command = /^[a-z]+(?:\.[a-z-]+)+$/;

/** What is wrong with the map in `readme`. `types`: the text of the types' files; `commands`: id, the part it needs. */
export function mapProblems({
  readme,
  exports,
  types,
  commands,
  packages,
  isPath,
  tagOf = () => undefined,
  left = Left,
  known = left === Left ? Known : undefined,
}) {
  const section = /## What to use for what\n([^]*?)\n## /.exec(readme)?.[1];
  const rows = [...(section ?? '').matchAll(/^\| (?!-)(.+) \|$/gm)].slice(1).map((m) => m[1].split(/ *(?<!\\)\| */));
  if (!rows.length) return ['the README has no map'];
  const wrong = [];
  const on = new Set();
  const has = (name) => new RegExp(`\\b${name}\\b\\??[:(<]`).test(types);
  /** What a call of here says it takes: its own text and that of the types it names, the parts of a place left out. */
  const { calls, declared } = readTypes(types);
  const reach = (text, seen = new Set()) =>
    text +
    [...text.matchAll(/\b[A-Z]\w+/g)]
      .filter(([t]) => declared.has(t) && !seen.has(t) && seen.add(t))
      .map(([t]) => (t === 'PartNode' || t === 'Part' ? '' : reach(declared.get(t), seen)))
      .join('\n');
  for (const [need, use = '', where = ''] of rows) {
    const no = (why) => wrong.push(`"${need}": ${why}`);
    const tokens = (text) => [...text.matchAll(/`([^`]+)`/g)].map((m) => m[1]);
    const paths = tokens(use + where).filter((t) => t.startsWith('@molstar/'));
    for (const t of tokens(`${use} ${where}`)) {
      const tag = /^<([a-z]+-[a-z-]+)([^<>]*)>(<\/\1>)?$/.exec(t);
      const call = /^(\.?)(?:\w+(\.))?(\w+)\(([^]*)\)$/.exec(t);
      if (t.startsWith('@molstar/')) {
        const name = t.split('/').slice(0, 2).join('/');
        if (!packages.includes(name) || !isPath(t)) no(`there is no ${t}`);
        on.add(name);
      } else if (tag) {
        // an element of a package of the row, with attributes it takes
        const [, name, inside, end] = tag;
        const takes = paths.map((p) => tagOf(p, name)).find(Boolean);
        if (!takes) no(`there is no <${name}> in ${paths.join(' or ') || 'a package that the row names'}`);
        for (const [, attribute] of inside.replace(/"[^"]*"/g, '').matchAll(/([\w-]+)/g))
          if (takes && !takes.includes(attribute)) no(`<${name}> takes no ${attribute}`);
        if (!end) no(`<${name}> is not closed: HTML has no <${name} />`);
      } else if (Command.test(t) && !t.endsWith('.js')) {
        if (!commands.has(t)) no(`there is no command ${t}`);
        const part = commands.get(t);
        if (part && !where.includes(`\`${part}\``)) no(`${t} needs ${part}, which its "It is" does not say`);
        on.add(t);
      } else if (call) {
        const [, dot, of, name, args] = call;
        const owner = of && /^(\w+)\.\w+\(/.exec(t)?.[1];
        const type = owner && declared.get(owner[0].toUpperCase() + owner.slice(1));
        const isThere = type
          ? new RegExp(`\\b${name}\\b\\??[(:<]`).test(type)
          : dot || of
            ? has(name)
            : exports.includes(name);
        if (!isThere) no(`there is no ${owner && type ? `${owner}.` : ''}${name}()`);
        const takes = !dot && !of && calls.has(name) ? reach(calls.get(name)) : types;
        // (its fields, not the values written for them)
        for (const [, inside] of args.matchAll(/\{([^}]*)\}/g))
          for (const [field] of inside.replace(/:\s*(?:'[^']*'|true|false)/g, '').matchAll(/\w+/g))
            if (!new RegExp(`\\b${field}\\b\\??[:(<]`).test(takes)) no(`${name} takes no ${field}`);
        if (!dot && !of) on.add(name);
      } else if (/^\w+$/.test(t)) {
        // a name of here, a feature, or what a package of the row exports
        const isFeature = [...commands.values()].includes(t) || types.includes(`'${t}'`);
        if (!exports.includes(t) && !isFeature && !paths.some((p) => isPath(p, t))) no(`there is no ${t}`);
        if (exports.includes(t)) on.add(t);
      } else if (!/^molstar-\w+\.js$/.test(t)) no(`${t} is not understood`);
    }
  }
  const matches = (pattern, name) =>
    pattern.includes('*')
      ? name.startsWith(pattern.split('*')[0]) && name.endsWith(pattern.split('*')[1])
      : pattern === name;
  const all = [...exports, ...commands.keys(), ...packages.filter((p) => p !== 'molstar')];
  for (const name of all)
    if (!on.has(name) && !Object.keys(left).some((l) => matches(l, name)))
      wrong.push(`${name} is not on the map, nor left off it with why (scripts/view-map.mjs, Left)`);
  // an area left off is left off as it was: a new command in one is looked at too
  const areas = new Map();
  for (const id of commands.keys())
    if (!on.has(id))
      areas.set(id.split('.')[0], [...(areas.get(id.split('.')[0]) ?? []), id.split('.').slice(1).join('.')]);
  for (const [area, ids] of known ? areas : []) {
    const was = known[area]?.split(' ') ?? [];
    const [more, less] = [ids.filter((n) => !was.includes(n)), was.filter((n) => !ids.includes(n))];
    if (more.length) wrong.push(`${area}: ${more.join(', ')}: new and not on the map: put it there, or in \`Known\``);
    if (less.length) wrong.push(`${area}: ${less.join(', ')}: in \`Known\`, and gone or on the map`);
  }
  for (const l of Object.keys(left)) {
    const named = all.filter((name) => matches(l, name));
    if (named.every((name) => on.has(name)))
      wrong.push(`${l} is left off the map, and ${named.length ? 'is on it' : 'there is none'}`);
  }
  return wrong;
}

/** The workspace's packages, and whether a path of one, with a name in it, is there. */
export function packagesOf(root) {
  const { packages } = JSON.parse(fs.readFileSync(path.join(root, 'scripts/workspace/inventory.json'), 'utf8'));
  const at = new Map(packages.filter((p) => !p.private).map((p) => [p.name, path.join(root, p.path)]));
  return {
    packages: [...at.keys()],
    isPath(specifier, name) {
      const [scope, pkg, ...rest] = specifier.split('/');
      const dir = at.get(`${scope}/${pkg}`);
      if (!dir) return false;
      if (!rest.length && !name) return true;
      const { exports } = JSON.parse(fs.readFileSync(path.join(dir, 'package.json'), 'utf8'));
      const types = resolveExport(exports, rest.length ? `./${rest.join('/')}` : '.')?.types;
      const file = types && path.join(dir, types);
      return (
        !!file && fs.existsSync(file) && (!name || new RegExp(`\\b${name}\\b`).test(fs.readFileSync(file, 'utf8')))
      );
    },
    /**
     * The attributes of an element that a package defines (none: it defines no such element): its types say the tag in
     * `HTMLElementTagNameMap`, `'x-y': XyElement`, and the attributes in `XyAttributes`.
     */
    tagOf(specifier, tag) {
      const dir = at.get(specifier.split('/').slice(0, 2).join('/'));
      const lib = dir && path.join(dir, 'lib');
      if (!lib || !fs.existsSync(lib)) return undefined;
      for (const file of fs.readdirSync(lib).filter((f) => f.endsWith('.d.ts'))) {
        const text = fs.readFileSync(path.join(lib, file), 'utf8').replace(/\/\*[^]*?\*\//g, '');
        const element = new RegExp(`HTMLElementTagNameMap \\{[^}]*'${tag}': (\\w+)Element\\b`).exec(text)?.[1];
        const attributes = element && new RegExp(`interface ${element}Attributes \\{([^}]*)\\}`).exec(text)?.[1];
        if (attributes !== undefined) return [...attributes.matchAll(/([\w-]+)\??:/g)].map((m) => m[1]);
      }
      return undefined;
    },
  };
}
