/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A param's name as its label (styles §2, sentence case): the words of a camelCase, snake_case or kebab-case name
// (split on case and digit boundaries: `useHiZ`, `blur2D`), the first capitalized, the rest lower; a word already in
// capitals kept as written (`SASA`, `Å`), an initialism in capitals (`targetFps` → "Target FPS"), a name spelled its
// own way (`hiZ` → "Hi-Z", `pdbeUrl` → "PDBe URL"). Every form derives a label without its own `label` here, so all
// read alike.

/** Words written in capitals wherever they stand. */
const Initialisms = new Set([
  'xr',
  'vr',
  'ar',
  'ui',
  'id',
  'url',
  'api',
  'fps',
  'dpi',
  'gpu',
  'cpu',
  'rgb',
  'rgba',
  'hsl',
  'png',
  'jpeg',
  'svg',
  'pdb',
  'cif',
  'nmr',
  'em',
  'ssao',
  'wboit',
  'dpoit',
  'lod',
  'rmsd',
  'sasa',
  'dna',
  'rna',
  '2d',
  '3d',
]);

/** Names (one word, or two read as one) with a spelling of their own: a product's, a technique's. */
const Spelled: Readonly<Record<string, string>> = {
  hiz: 'Hi-Z',
  pdbe: 'PDBe',
  webgl: 'WebGL',
  webgl1: 'WebGL 1',
  webgl2: 'WebGL 2',
  webgpu: 'WebGPU',
  webxr: 'WebXR',
  // a 3-10 helix (secondary structure's `threeTenHelix`), as a structural biologist writes it
  threeten: '3-10',
};

/**
 * A name's words: runs of capitals (`SASA`, `RMSD` before `Value`), a capital and its lower case letters (`Hi`), lower
 * case letters, digits with a capital after them (`2D`), digits; any other character separates.
 */
const Word = /\p{Lu}+(?!\p{Ll})|\p{Lu}?\p{Ll}+|\d+\p{Lu}(?!\p{Ll})|\d+/gu;

/** A word as it stands in the label: spelled its own way, an initialism, as written in capitals, else lower case. */
function wordOf(w: string): string {
  const lower = w.toLowerCase();
  if (Spelled[lower]) return Spelled[lower];
  if (Initialisms.has(lower)) return w.toUpperCase();
  return /\p{Ll}/u.test(w) ? lower : w;
}

/** `name` as a label in sentence case. */
export function nameToLabel(name: string): string {
  const parts = name.match(Word) ?? [];
  if (!parts.length) return name;
  const words: string[] = [];
  for (let i = 0; i < parts.length; i++) {
    // two words read as one name (`hi` `Z`, `webgl` `2`)
    const pair = i + 1 < parts.length ? Spelled[(parts[i] + parts[i + 1]).toLowerCase()] : undefined;
    if (pair) {
      words.push(pair);
      i++;
    } else words.push(wordOf(parts[i]));
  }
  words[0] = words[0][0].toUpperCase() + words[0].slice(1);
  return words.join(' ');
}
