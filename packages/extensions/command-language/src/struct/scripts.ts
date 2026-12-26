/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `@molstar/command-language-extension/scripts` (_spec §12): PyMOL's, VMD's and ChimeraX's text as a page's scene, with
// no `mount`: for one's own `createMount([Scripts, …])`. The values are in the page's start; the languages come with the
// first scene.

import type { AddedWord, StructPlugin } from '@molstar/struct-plugin';
import type { Scene, SceneHost, SceneSpec, ViewResult } from '@molstar/struct-plugin/mvs';
import type { Dialect } from '../language/ir.js';

export type { AddedWord } from '@molstar/struct-plugin';

const Mark = Symbol.for('molstar.script');

/** A file a script loads or runs by its name. */
export type GivenFile = File | { readonly name: string; readonly data: string | Uint8Array };

export interface ScriptOptions {
  /** What the script names: `load model.pdb`, `@style.pml`. */
  readonly files?: readonly GivenFile[];
  /** Words of the page's own, commands and selections, for this script. */
  readonly words?: readonly AddedWord[];
}

/** A text in one of the three languages: a page's whole scene. */
export interface Script extends ScriptOptions {
  readonly language: Dialect;
  readonly text: string;
}

const Names: Readonly<Record<Dialect, string>> = { pymol: 'PyMOL', vmd: 'VMD', chimerax: 'ChimeraX' };
const Options: Readonly<Record<keyof ScriptOptions, 1>> = { files: 1, words: 1 };

const script =
  (language: Dialect) =>
  (text: string, options: ScriptOptions = {}): Script => {
    const call = `${language}(text, options)`;
    if (typeof text !== 'string')
      throw new TypeError(`${call}: the text is ${Names[language]}'s commands, a line each`);
    const unknown = Object.keys(options).find((k) => !Object.hasOwn(Options, k));
    if (unknown) throw new TypeError(`${call} has no option "${unknown}": there are files and words`);
    const { files, words } = options;
    const value = { language, text, ...(files ? { files } : {}), ...(words ? { words } : {}) };
    return Object.freeze(Object.defineProperty(value, Mark, { value: true }));
  };

/** PyMOL's commands: `pymol('fetch 1cbs; as cartoon; color red, resn REA')`. */
export const pymol = script('pymol');
/** VMD's (Tcl). */
export const vmd = script('vmd');
/** ChimeraX's. */
export const chimerax = script('chimerax');

export const isScript = (v: unknown): v is Script => typeof v === 'object' && v !== null && Mark in v;

/** What a command said: `did` what it did, `value` what it answers (`count_atoms`), a `warning`, a `note`. */
export interface ScriptSaid {
  readonly line: number;
  readonly source: string;
  readonly kind: 'did' | 'value' | 'warning' | 'note';
  readonly text: string;
}

/** What `run` came to: a value, never a rejection. */
export interface ScriptResult extends ViewResult {
  readonly outputs: readonly ScriptSaid[];
  /** The images its commands made (`png figure.png`, `save figure.png`). */
  readonly files: readonly File[];
}

export interface RunOptions {
  /** Whose reads its addresses are. Default `file`: the page's own folder and public `https:`. */
  readonly readAs?: 'file' | 'url' | 'person' | 'host';
  readonly signal?: AbortSignal;
}

/** What `mount` gives, of this flavor or another. */
export interface ScriptView {
  readonly ready: Promise<unknown>;
  readonly plugin: Promise<StructPlugin | undefined>;
}

/**
 * A script's commands on what a view shows now, once, one undo step; failed, nothing of it stays. The scene's next
 * `update` does not know of it.
 */
export async function run(view: ScriptView, script: Script, options: RunOptions = {}): Promise<ScriptResult> {
  if (!isScript(script)) throw new TypeError(`run(view, script): the script is ${Scripts.example}`);
  return (await import('./scene/run.js')).runOn(view, script, options);
}

/** Scripts as a page's scene, for one's own `createMount([Scripts, …])`. */
export const Scripts: SceneSpec<Script> = {
  id: 'script',
  is: isScript,
  example: "pymol('fetch 1cbs; as cartoon'), or vmd(…), chimerax(…)",
  open(host: SceneHost): Scene<Script> {
    let scene: Promise<Scene<Script>> | undefined;
    let shown: Scene<Script> | undefined;
    return {
      about: (ref) => shown?.about?.(ref),
      get beside() {
        return shown?.beside ?? [];
      },
      async show(values, when) {
        scene ??= import('./scene/scene.js').then((m) => new m.ScriptScene(host));
        scene.catch(() => (scene = undefined));
        shown = await scene;
        return shown.show(values, when);
      },
    };
  },
};
