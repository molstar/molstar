/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A param's name as its label (styles §2, sentence case): the words of a camelCase, snake_case or kebab-case name
// (split on case and digit boundaries: `useHiZ`, `blur2D`), the first capitalized, the rest lower; a word already in
// capitals kept as written (`XR`, `Å`), an initialism in capitals (`targetFps` → "Target FPS"), a name spelled its
// own way (`hiZ` → "Hi-Z", `webgl2` → "WebGL 2"). Every form derives a label without its own `label` here, so all
// read alike. The words here are the web's and drawing's; a domain's come from its app (`addLabelWords`).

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
  'ssao',
  'wboit',
  'dpoit',
  'lod',
  '2d',
  '3d',
]);

/** Names (one word, or two read as one) with a spelling of their own: a product's, a technique's. */
const Spelled: Record<string, string> = {
  hiz: 'Hi-Z',
  webgl: 'WebGL',
  webgl1: 'WebGL 1',
  webgl2: 'WebGL 2',
  webgpu: 'WebGPU',
  webxr: 'WebXR',
};

/** The words a domain adds to the rule (styles §2): its initialisms, and its names spelled their own way. */
export interface LabelWords {
  /** Words written in capitals wherever they stand (`rmsd` → "RMSD"); any case. */
  readonly initialisms?: readonly string[];
  /** A name (one word, or two read as one: `threeTen`) and its spelling (`3-10`); the name in any case. */
  readonly spelled?: Readonly<Record<string, string>>;
}

/**
 * Adds a domain's words to every label the rule makes (styles §2), once at the app's composition: a word already there
 * is kept as it was (added twice, kept once). Returns what removes the words this call added (a test that adds its own
 * restores: files share their worker's registry).
 */
export function addLabelWords(words: LabelWords): () => void {
  const initialisms: string[] = [];
  const spelled: string[] = [];
  for (const w of words.initialisms ?? []) {
    const lower = w.toLowerCase();
    if (Initialisms.has(lower)) continue;
    Initialisms.add(lower);
    initialisms.push(lower);
  }
  for (const [name, spelling] of Object.entries(words.spelled ?? {})) {
    const lower = name.toLowerCase();
    if (Object.hasOwn(Spelled, lower)) continue;
    Spelled[lower] = spelling;
    spelled.push(lower);
  }
  return () => {
    for (const w of initialisms) Initialisms.delete(w);
    for (const w of spelled) delete Spelled[w];
  };
}

/**
 * A name's words: runs of capitals (`SASA`, `RMSD` before `Value`), a capital and its lower case letters (`Hi`), lower
 * case letters, digits with a capital after them (`2D`), digits; any other character separates.
 */
const Word = /\p{Lu}+(?!\p{Ll})|\p{Lu}?\p{Ll}+|\d+\p{Lu}(?!\p{Ll})|\d+/gu;

/** A word as it stands in the label: spelled its own way, an initialism, as written in capitals, else lower case. */
function wordOf(w: string): string {
  const lower = w.toLowerCase();
  if (Object.hasOwn(Spelled, lower)) return Spelled[lower];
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
    const two = i + 1 < parts.length ? (parts[i] + parts[i + 1]).toLowerCase() : undefined;
    const pair = two !== undefined && Object.hasOwn(Spelled, two) ? Spelled[two] : undefined;
    if (pair) {
      words.push(pair);
      i++;
    } else words.push(wordOf(parts[i]));
  }
  words[0] = words[0][0].toUpperCase() + words[0].slice(1);
  return words.join(' ');
}
