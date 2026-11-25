/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Fake data for the Command language mock: a stand-in for the extension's language (what a line will do, its errors,
// its completions, what a run prints), enough to play the Console and the command menu's prefixes. The words follow the
// extension's (`packages/extensions/command-language/src/language/`: describe, diagnostics, completion); nothing here
// parses for real. The extension package is not imported (the brief).

export type Dialect = 'pymol' | 'vmd';
export const Dialects: readonly Dialect[] = ['pymol', 'vmd'];
export const DialectNames: Readonly<Record<Dialect, string>> = { pymol: 'PyMOL', vmd: 'VMD' };

export type ConsoleLineKind = 'did' | 'value' | 'warning' | 'note' | 'error';

/** One thing a run said: what it did, what a read printed, a warning, a note, an error with its hint. */
export interface ConsoleLine {
  readonly kind: ConsoleLineKind;
  readonly text: string;
  readonly hint?: string;
}

/** One submission in the transcript (the extension's `ConsoleEntry`). */
export interface ConsoleEntry {
  readonly id: number;
  readonly dialect: Dialect;
  /** What ran: the text. */
  readonly input: string;
  /** A script file's name, when the text came from one (Import, a drop). */
  readonly file?: string;
  readonly state: 'running' | 'done' | 'failed';
  readonly lines: readonly ConsoleLine[];
  readonly ms?: number;
}

/** What the input will do, read as it is typed (the composer's live line). */
export type Inspection =
  | { readonly kind: 'empty' }
  | { readonly kind: 'ready'; readonly dialect: Dialect; readonly does: string; readonly warnings: readonly string[] }
  | { readonly kind: 'error'; readonly dialect: Dialect; readonly message: string; readonly hint?: string };

export type CompletionKind = 'command' | 'rep' | 'color' | 'keyword' | 'object' | 'setting' | 'file';

export interface Completion {
  readonly label: string;
  readonly detail?: string;
  readonly kind: CompletionKind;
  /** A color's value (a data color), for its swatch. */
  readonly color?: string;
  /** The input with it taken. */
  readonly text: string;
}

/** The command being typed: its usage, the argument being typed, what it does. */
export interface Signature {
  readonly usage: string;
  readonly active: string;
  readonly summary: string;
}

export interface Assist {
  readonly items: readonly Completion[];
  readonly typed: string;
  readonly signature?: Signature;
}

/** Lines that show what each dialect reads (the empty console's examples; the extension's `ConsoleExamples`). */
export const ConsoleExamples: Readonly<Record<Dialect, readonly string[]>> = {
  pymol: ['fetch 1cbs', 'as cartoon', 'show sticks, resn REA', 'color slate, chain A', 'zoom resn REA, 5', 'help'],
  vmd: [
    'mol pdbload 1cbs',
    'mol representation NewCartoon',
    'mol color Structure',
    'mol addrep top',
    'set sel [atomselect top "resname REA"]',
    'help',
  ],
};

/** The binding-site figure (the extension's `examples.ts`, shortened): a script to drop, import and run. */
export const BindingSiteScript = {
  name: 'binding-site.pml',
  loads: '1cbs.cif',
  text: `# Retinoic acid in CRABP-II (1CBS): the pocket around the ligand
load 1cbs.cif, cbs
hide everything
show cartoon
color grey80, cbs
set cartoon_transparency, 0.5
select lig, resn REA
select pocket, byres (polymer within 5 of lig)
show sticks, lig or pocket
util.cbag lig
distance polar, lig and elem O, pocket and (elem N or elem O), 4.0
label pocket and name CA, resn
orient lig
count_atoms pocket`,
};

/** A script that does not read: two errors, both said before anything runs. */
export const BrokenScript = `# The pocket, by hand
fetch 1cbs, cbs
as cartoon
select pocket, byres (polymer within 5 of resn REA)
alter pocket, b=0
shw sticks, pocket
color orange, pocket
zoom pocket`;

/** A script that reads but fails while it runs (a fetch of an entry that does not exist): rolled back whole. */
export const FailingScript = `fetch 1cbs, cbs
as cartoon
fetch 9xyz, other
align other, cbs
zoom`;

// --- What a line does (the extension's `describeCommand`, by hand for the lines the mock knows) ---

const PymolCommands = [
  'fetch',
  'load',
  'show',
  'hide',
  'as',
  'color',
  'set',
  'select',
  'deselect',
  'zoom',
  'orient',
  'center',
  'distance',
  'label',
  'count_atoms',
  'get_names',
  'spectrum',
  'bg_color',
  'util.cbag',
  'util.cbac',
  'util.cbc',
  'align',
  'help',
  'undo',
  'redo',
];
const VmdCommands = ['mol', 'color', 'axes', 'display', 'set', 'puts', 'atomselect', 'help'];

/** PyMOL commands Mol* does not do (the extension's `pymol/unsupported.ts`): what it is, and what to do instead. */
const PymolUnsupported: Readonly<Record<string, { why: string; hint: string }>> = {
  alter: {
    why: 'Changing atom properties with Python expressions is not supported.',
    hint: 'Mol* shows structures as they are loaded; it does not edit them.',
  },
  iterate: { why: 'Reading properties with Python is not supported yet.', hint: '`count_atoms` counts a selection.' },
  python: { why: 'Python blocks are not run.', hint: 'Scripts here are PyMOL commands; Python is not run.' },
  ray: { why: 'Ray tracing is not supported.', hint: 'Export an image from the Export card.' },
};

/** Typos the mock knows ("did you mean"). */
const Near: Readonly<Record<string, string>> = { shw: 'show', colr: 'color', zom: 'zoom', fecth: 'fetch' };

const reps: Readonly<Record<string, string>> = {
  cartoon: 'cartoon',
  sticks: 'sticks',
  spheres: 'spheres',
  surface: 'surface',
  lines: 'lines',
  ribbon: 'ribbon',
  everything: 'everything',
};

const quoted = (sel: string) => (sel.trim() && sel.trim() !== 'all' ? `'${sel.trim()}'` : 'everything');

function describePymol(cmd: string, args: string[]): string | { error: string; hint?: string } {
  const a = (i: number) => (args[i] ?? '').trim();
  switch (cmd) {
    case 'fetch':
      return `Load ${a(0).toUpperCase()} from the PDB as ${a(1) || a(0)}`;
    case 'load':
      return `Load ${a(0)} as ${a(1) || a(0).replace(/\..*$/, '')}`;
    case 'show':
    case 'hide': {
      const rep = a(0) || 'everything';
      if (!reps[rep])
        return {
          error: `no representation \`${rep}\``,
          hint: 'Representations: cartoon, sticks, spheres, surface, lines, ribbon.',
        };
      return `${cmd === 'show' ? 'Show' : 'Hide'} ${quoted(a(1))} as ${rep}`;
    }
    case 'as':
      return `Show ${quoted(a(1))} as only ${a(0) || 'lines'}`;
    case 'color':
      if (!a(0)) return { error: '`color` needs a color', hint: 'color red, chain A' };
      return `Color ${quoted(a(1))} ${a(0)}`;
    case 'set':
      return `Set the ${a(0).replace(/_/g, ' ')}`;
    case 'select':
      return `Name ${quoted(a(1))} ${a(0)}`;
    case 'deselect':
      return 'Clear the selection';
    case 'zoom':
    case 'center':
      return `Frame ${quoted(a(0))}`;
    case 'orient':
      return `Orient on ${quoted(a(0))}`;
    case 'distance':
      return `Measure the distances of ${quoted(a(1))}, ${quoted(a(2))}`;
    case 'label':
      return `Label ${quoted(a(0))}`;
    case 'count_atoms':
      return `Count the atoms of ${quoted(a(0))}`;
    case 'get_names':
      return 'List the names';
    case 'spectrum':
      return `Color ${quoted(a(2))} by ${a(0) || 'count'}`;
    case 'bg_color':
      return `Set the background ${a(0)}`;
    case 'util.cbag':
    case 'util.cbac':
    case 'util.cbc':
      return `Color ${quoted(a(0))} by element`;
    case 'align':
      return `Superpose ${quoted(a(0))} on ${quoted(a(1))}`;
    case 'help':
      return 'List the commands';
    case 'undo':
      return 'Undo the last step';
    case 'redo':
      return 'Redo the last step';
  }
  return { error: `no command \`${cmd}\`` };
}

function describeVmd(line: string): string | { error: string; hint?: string } {
  const w = line.trim().split(/\s+/);
  if (w[0].startsWith('$')) return 'Count the atoms of sel';
  if (w[0] === 'mol') {
    switch (w[1]) {
      case 'new':
      case 'pdbload':
        return `Load ${w[2]?.toUpperCase() ?? ''} as the top molecule`;
      case 'delrep':
        return `Remove rep ${w[2]} of ${w[3] ?? 'top'}`;
      case 'representation':
      case 'color':
      case 'selection':
      case 'material':
        return `Set the next rep’s ${w[1] === 'representation' ? 'style' : w[1]}`;
      case 'addrep':
        return `Add a rep to ${w[2] ?? 'top'}`;
    }
    return {
      error: `no \`mol ${w[1] ?? ''}\` subcommand`,
      hint: 'mol new, mol addrep, mol delrep, mol representation …',
    };
  }
  switch (w[0]) {
    case 'color':
      return 'Set the background';
    case 'axes':
      return 'Hide the axes';
    case 'display':
      return 'Set the projection';
    case 'set':
      return `Name ${w[1]}`;
    case 'puts':
      return 'Print a line';
    case 'help':
      return 'List the commands';
  }
  return { error: `no command \`${w[0]}\`` };
}

/** The lines of a submission that are commands (comments and blank lines left out), with their 1-based line numbers. */
function commandLines(text: string): { at: number; line: string }[] {
  return text
    .split('\n')
    .map((line, i) => ({ at: i + 1, line: line.trim() }))
    .filter((l) => l.line && !l.line.startsWith('#'));
}

/** A `pymol ` or `vmd ` first word overrides the dialect (the extension's `dialectPrefix`). */
export function dialectPrefix(text: string): { dialect: Dialect; rest: string } | undefined {
  const m = /^(pymol|vmd)\s+/.exec(text);
  return m ? { dialect: m[1] as Dialect, rest: text.slice(m[0].length) } : undefined;
}

interface Compiled {
  readonly does: readonly string[];
  readonly errors: readonly { readonly at: number; readonly message: string; readonly hint?: string }[];
  readonly warnings: readonly string[];
}

function compile(text: string, dialect: Dialect): Compiled {
  const does: string[] = [];
  const errors: { at: number; message: string; hint?: string }[] = [];
  const warnings: string[] = [];
  for (const { at, line } of commandLines(text)) {
    if (dialect === 'pymol') {
      const [cmd, ...rest] = line.split(/\s+/);
      const args = rest.join(' ').split(',');
      if (cmd === 'mol') {
        errors.push({ at, message: '`mol` is VMD’s', hint: 'Type vmd mol … or switch to VMD.' });
        continue;
      }
      const un = PymolUnsupported[cmd];
      if (un) {
        errors.push({ at, message: `\`${cmd}\`: ${un.why}`, hint: un.hint });
        continue;
      }
      if (!PymolCommands.includes(cmd)) {
        const near = Near[cmd];
        errors.push({ at, message: `no command \`${cmd}\``, hint: near ? `Did you mean \`${near}\`?` : undefined });
        continue;
      }
      const d = describePymol(cmd, args);
      if (typeof d === 'string') does.push(d);
      else errors.push({ at, message: d.error, hint: d.hint });
      if (cmd === 'set' && args[0]?.includes('transparency')) warnings.push('transparent in every representation');
      if (cmd === 'orient') warnings.push('orients along the structure');
    } else {
      const head = line.split(/\s+/)[0];
      if (!VmdCommands.includes(head) && !head.startsWith('$')) {
        errors.push({
          at,
          message: `no command \`${head}\``,
          hint: PymolCommands.includes(head) ? `\`${head}\` is PyMOL’s: type pymol ${head} …` : undefined,
        });
        continue;
      }
      const d = describeVmd(line);
      if (typeof d === 'string') does.push(d);
      else errors.push({ at, message: d.error, hint: d.hint });
    }
  }
  return { does, errors, warnings };
}

/** "line 6: no command `shw`" (the extension's `formatDiagnostic`: single-line text omits the line). */
const where = (text: string, at: number) => (text.includes('\n') ? `line ${at}: ` : '');

/** What a submission will do, or why it will not (nothing runs). */
export function inspect(text: string, fallback: Dialect): Inspection {
  const prefixed = dialectPrefix(text);
  const dialect = prefixed?.dialect ?? fallback;
  const body = prefixed ? prefixed.rest : text;
  if (!commandLines(body).length) return { kind: 'empty' };
  const c = compile(body, dialect);
  if (c.errors.length) {
    const e = c.errors[0];
    const more = c.errors.length > 1 ? ` (and ${c.errors.length - 1} more)` : '';
    return { kind: 'error', dialect, message: `${where(body, e.at)}${e.message}${more}`, hint: e.hint };
  }
  const does =
    c.does.length > 3 ? `${c.does.slice(0, 3).join('; ')}; and ${c.does.length - 3} more` : c.does.join('; ');
  return { kind: 'ready', dialect, does, warnings: c.warnings };
}

const Past: Readonly<Record<string, string>> = {
  Load: 'Loaded',
  Show: 'Shown',
  Hide: 'Hidden',
  Color: 'Colored',
  Name: 'Named',
  Frame: 'Framed',
  Orient: 'Oriented',
  Measure: 'Measured',
  Label: 'Labelled',
  Superpose: 'Superposed',
  Clear: 'Cleared',
  Add: 'Added',
  Remove: 'Removed',
  Undo: 'Undid',
  Redo: 'Redid',
};

/** What a run did, in the results' words ("Shown 'resn REA' as sticks": ux-principles §3, results are words). */
const past = (does: string) => does.replace(/^\w+/, (w) => Past[w] ?? w);

/** What a run says (a stand-in for `script.run`'s result): one step, all or nothing. */
export function run(text: string, fallback: Dialect): Omit<ConsoleEntry, 'id' | 'file'> {
  const prefixed = dialectPrefix(text);
  const dialect = prefixed?.dialect ?? fallback;
  const body = prefixed ? prefixed.rest : text;
  const c = compile(body, dialect);
  const ms = 12 + ((body.length * 7) % 180);
  // Every error at once, before anything runs (_spec §6, §7).
  if (c.errors.length) {
    return {
      dialect,
      input: text,
      state: 'failed',
      ms,
      lines: c.errors.map((e) => ({ kind: 'error' as const, text: `${where(body, e.at)}${e.message}`, hint: e.hint })),
    };
  }
  // A runtime failure stops the run at its line; the step's checkpoint is restored (EC-228).
  const missing = commandLines(body).find((l) => /^fetch\s+9xyz/i.test(l.line));
  if (missing) {
    return {
      dialect,
      input: text,
      state: 'failed',
      ms: ms + 640,
      lines: [
        {
          kind: 'error',
          text: `${where(body, missing.at)}No entry 9XYZ in the PDB.`,
          hint: 'Check the id, or load the file.',
        },
        { kind: 'note', text: `Nothing was applied: the ${missing.at - 1} lines before it were undone.` },
      ],
    };
  }
  const lines: ConsoleLine[] = [];
  for (const { line } of commandLines(body)) {
    if (/^count_atoms\s+pocket/.test(line)) lines.push({ kind: 'value', text: 'count_atoms: 213 atoms' });
    else if (/^count_atoms/.test(line)) lines.push({ kind: 'value', text: 'count_atoms: 20 atoms' });
    else if (/^get_names/.test(line)) lines.push({ kind: 'value', text: 'cbs lig pocket' });
    else if (/^\$sel num/.test(line)) lines.push({ kind: 'value', text: '20' });
    else if (/^puts/.test(line)) lines.push({ kind: 'value', text: line.replace(/^puts\s+"?|"$/g, '') });
    else if (/^help$/.test(line))
      lines.push({
        kind: 'value',
        text:
          dialect === 'pymol'
            ? 'fetch, load, show, hide, as, color, select, zoom, orient, … (68 commands)'
            : 'mol, color, axes, display, atomselect, … (41 commands)',
      });
  }
  for (const w of c.warnings) lines.push({ kind: 'warning', text: w });
  if (!lines.some((l) => l.kind === 'value'))
    lines.unshift({
      kind: 'did',
      text:
        c.does.length > 1
          ? `Ran ${c.does.length} ${DialectNames[dialect]} commands as one step`
          : past(c.does[0] ?? 'Nothing to run'),
    });
  return { dialect, input: text, state: 'done', ms, lines };
}

// --- Completion (the extension's `complete`, for the words the mock knows) ---

const Signatures: Readonly<Record<string, { params: readonly string[]; summary: string }>> = {
  show: { params: ['representation', 'selection'], summary: 'Shows the selection as the representation.' },
  hide: { params: ['representation', 'selection'], summary: 'Hides the representation of the selection.' },
  as: { params: ['representation', 'selection'], summary: 'Shows the selection as the representation only.' },
  color: { params: ['color', 'selection'], summary: 'Colors the selection.' },
  zoom: { params: ['selection', 'buffer'], summary: 'Frames the selection.' },
  select: { params: ['name', 'selection'], summary: 'Names a selection.' },
};

const Colors: readonly (readonly [string, string])[] = [
  ['red', '#ff0000'],
  ['orange', '#ff8000'],
  ['yellow', '#ffff00'],
  ['green', '#00ff00'],
  ['cyan', '#00ffff'],
  ['slate', '#8080ff'],
  ['blue', '#0000ff'],
  ['magenta', '#ff00ff'],
  ['grey80', '#cccccc'],
  ['white', '#ffffff'],
];

const SelectionWords: readonly (readonly [string, string])[] = [
  ['resn', 'residue name'],
  ['resi', 'residue number'],
  ['chain', 'chain id'],
  ['name', 'atom name'],
  ['elem', 'element'],
  ['polymer', 'keyword'],
  ['organic', 'keyword'],
  ['solvent', 'keyword'],
  ['within', 'operator'],
  ['byres', 'operator'],
  ['lig', 'named selection'],
  ['pocket', 'named selection'],
];

const ResidueNames: readonly (readonly [string, string])[] = [
  ['REA', 'retinoic acid · 1 residue'],
  ['HOH', 'water · 102 residues'],
  ['ALA', 'alanine · 9 residues'],
  ['ARG', 'arginine · 6 residues'],
];

const CommandDetails: Readonly<Record<string, string>> = {
  fetch: 'loads an entry from the PDB',
  load: 'loads a file',
  show: 'shows a representation',
  hide: 'hides a representation',
  as: 'shows only a representation',
  color: 'colors a selection',
  count_atoms: 'counts the atoms',
  select: 'names a selection',
  set: 'sets a setting',
  zoom: 'frames a selection',
};

/**
 * The completions of the word at the input's end, and the command it is in. An empty input has none unless `asked`
 * (Mod+I: every command).
 */
export function assist(text: string, fallback: Dialect, asked = false): Assist {
  const prefixed = dialectPrefix(text);
  const dialect = prefixed?.dialect ?? fallback;
  const head = prefixed ? text.slice(0, text.length - prefixed.rest.length) : '';
  const body = prefixed ? prefixed.rest : text;
  if (!body.trim() && !asked) return { items: [], typed: '' };
  const line = body.split('\n').pop() ?? '';
  const words = line.split(/\s+/);
  const cmd = words[0] ?? '';
  const typed = /[\w.+]*$/.exec(line)?.[0] ?? '';
  const before = body.slice(0, body.length - typed.length);
  const take = (label: string) => head + before + label;
  const matches = (label: string) =>
    !typed || (label.toLowerCase().startsWith(typed.toLowerCase()) && label.toLowerCase() !== typed.toLowerCase());
  const commands = dialect === 'pymol' ? PymolCommands : VmdCommands;
  // The command word.
  if (words.length <= 1) {
    const items = commands
      .filter(matches)
      .slice(0, asked ? 12 : 8)
      .map((c): Completion => ({ label: c, detail: CommandDetails[c], kind: 'command', text: take(c) }));
    return { items, typed };
  }
  const sig = Signatures[cmd];
  const argIndex = dialect === 'pymol' ? line.slice(cmd.length).split(',').length - 1 : words.length - 2;
  const param = sig?.params[argIndex];
  const signature = sig
    ? {
        usage: `${cmd} ${sig.params.map((p, k) => (k ? `, ${p}` : p)).join('')}`,
        active: param ?? '',
        summary: sig.summary,
      }
    : undefined;
  let items: Completion[] = [];
  if (param === 'representation')
    items = Object.keys(reps)
      .filter(matches)
      .map((r) => ({ label: r, kind: 'rep' as const, text: take(r) + (dialect === 'pymol' ? ', ' : ' ') }));
  else if (param === 'color')
    items = Colors.filter(([n]) => matches(n)).map(([n, c]) => ({
      label: n,
      kind: 'color' as const,
      color: c,
      text: take(n) + ', ',
    }));
  else if (param === 'selection') {
    const afterResn = /\bresn\s+[\w+]*$/i.test(line);
    items = (afterResn ? ResidueNames : SelectionWords)
      .filter(([n]) => matches(n))
      .map(([n, d]) => ({
        label: n,
        detail: d,
        kind: afterResn ? ('object' as const) : ('keyword' as const),
        text: take(n),
      }));
  }
  return { items: items.slice(0, 8), typed, signature };
}
