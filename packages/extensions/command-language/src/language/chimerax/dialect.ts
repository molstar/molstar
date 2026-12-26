/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { chimeraxColor } from '../colors.js';
import { fail, nearest, ScriptError, type Span, warning } from '../diagnostics.js';
import type { DialectImpl } from '../dialect.js';
import { chimeraxText } from '../selection.js';
import type { Compiled, Compiler } from '../table.js';
import { type GivenArg, helpAdded, helpWord, unknownCommandHint } from '../words.js';
import { ChimeraXArgs } from './args.js';
import { type ChimeraXCommand, ChimeraXCommands, ChimeraXCommandsByName } from './commands.js';
import { type ChimeraXUnit, noteAt, splitChimeraX } from './line.js';
import { ChimeraXAdorns, ChimeraXOffAlready, ChimeraXUnsupportedByName } from './unsupported.js';

// ChimeraX as a dialect (_spec §3.4), by its documentation: its help says so until someone compared it with the program.

const Beta = 'Beta: written by ChimeraX’s documentation, not compared with the program yet.';

const Names = [
  ...ChimeraXCommandsByName.keys(),
  ...Object.keys(ChimeraXAdorns),
  ...ChimeraXUnsupportedByName.keys(),
  'help',
];

/** The command a word is, or is the only beginning of (several names of one command are one). */
function commandNamed(word: string): string | undefined {
  const w = word.toLowerCase();
  if (!w || Names.includes(w)) return w || undefined;
  const some = Names.filter((n) => n.startsWith(w));
  const [first] = some;
  const one =
    some.length &&
    some.every((n) => (ChimeraXCommandsByName.get(n) ?? n) === (ChimeraXCommandsByName.get(first) ?? first));
  return one ? first : undefined;
}

export const ChimeraXDialect: DialectImpl = {
  id: 'chimerax',
  commands: ChimeraXCommands,
  split: splitChimeraX,
  selection: chimeraxText,
  color: (text) => chimeraxColor(text)?.rgb,
  has: (name) => Names.includes(name.replace(/^~/, '').toLowerCase()),
  includeOf(unit) {
    const { word, rest, restAt } = unit as ChimeraXUnit;
    const name = commandNamed(word) === 'open' && /^\s*["']?([^"']+\.cxc)["']?\s*$/i.exec(rest)?.[1];
    return name ? { name, at: { from: restAt, to: restAt + rest.length } } : undefined;
  },
  args(unit, params, c) {
    const a = new ChimeraXArgs(unit as ChimeraXUnit, unit.name, c);
    const given = new Map<string, GivenArg>();
    const open = [...params];
    const names = params.map((p) => p.name);
    for (let t = a.peek(); t; t = a.peek()) {
      // `around ligand` by name, or in order
      const named = names.find((n) => n.toLowerCase() === t!.text.toLowerCase());
      const param = named ? open.find((p) => p.name === named) : open[0];
      if (!param) {
        a.left(names);
        break;
      }
      if (named) a.next();
      open.splice(open.indexOf(param), 1);
      const at = a.peek()?.at ?? unit.at;
      const sel = param.kind === 'selection' ? a.spec() : undefined;
      const value = sel ? { text: sel.text, at } : a.next();
      if (value) given.set(param.name, value);
    }
    return given;
  },
  compile(unit, c) {
    try {
      return compile(unit as ChimeraXUnit, c);
    } catch (e) {
      // every refusal says what works
      const { diagnostic: d } = e as ScriptError;
      const name = commandNamed((unit as ChimeraXUnit).word);
      const command = name && ChimeraXCommandsByName.get(name);
      if (!(e instanceof ScriptError) || d.hint || !command) throw e;
      throw new ScriptError({ ...d, hint: `Written so: ${command.examples.slice(0, 2).join(', or ')}` });
    }
  },
};

function compile(u: ChimeraXUnit, c: Compiler): Compiled {
  const comment = noteAt(u.rest);
  if (comment !== undefined) {
    const note = u.rest.slice(comment);
    const at = { from: u.restAt + comment, to: u.restAt + u.rest.length };
    fail(
      'syntax',
      'A # after a command is a model, not a note: put ; before #.',
      at,
      `${u.source.slice(0, at.from - u.at.from).trimEnd()} ; ${note}`,
    );
  }
  const name = commandNamed(u.word);
  if (name === 'help') return [{ kind: 'print', text: helpText(u.rest.trim(), u.at, c) }];
  const command = name && ChimeraXCommandsByName.get(name);
  if (command) {
    const run = u.off ? command.off : command.compile;
    if (!run) fail('unknown-command', `There is no ~${command.name}.`, u.at, command.examples[0]);
    return run!.call(command, new ChimeraXArgs(u, command.usage, c), c);
  }
  if (name && Object.hasOwn(ChimeraXAdorns, name)) {
    c.report(warning('unsupported', `${name} is ignored. ${ChimeraXAdorns[name]}`, u.at));
    return [];
  }
  if (name && Object.hasOwn(ChimeraXOffAlready, name) && (u.off || /^\s*off\s*$/i.test(u.rest))) {
    c.report(warning('unsupported', `${name} is ignored. ${ChimeraXOffAlready[name]}`, u.at));
    return [];
  }
  const unsupported = name && ChimeraXUnsupportedByName.get(name);
  // cut short, it may as well be another program's (`mol` and molmap)
  if (unsupported && unsupported.name === u.word.toLowerCase())
    fail('unsupported', `ChimeraX’s ${unsupported.name}: ${unsupported.why}`, u.wordAt, unsupported.hint);
  if (unsupported) {
    const said = `ChimeraX’s ${unsupported.name}: ${unsupported.why}${unsupported.hint ? ` ${unsupported.hint}` : ''}`;
    fail('unknown-command', `'${u.word}' is no command read here.`, u.wordAt, said);
  }
  const several = u.word ? Names.filter((n) => n.startsWith(u.word.toLowerCase())) : [];
  if (several.length > 1) {
    return fail(
      'unknown-command',
      `'${u.word}' may be ${several.slice(0, 5).join(', ')}.`,
      u.wordAt,
      'Write more of it.',
    );
  }
  if (isSelection(`${u.word}${u.rest}`, u.at, c))
    fail(
      'unknown-command',
      `'${u.word}' is no command read here.`,
      u.wordAt,
      `This is a specification: select ${u.source}`,
    );
  const near = nearest(u.word, [...(c.state.words?.commands('chimerax') ?? []).map((w) => w.name), ...Names]);
  return fail('unknown-command', `'${u.word}' is no command read here.`, u.wordAt, unknownCommandHint(u.word, near));
}

function isSelection(text: string, at: Span, c: Compiler): boolean {
  try {
    chimeraxText(text, c.state, at);
    return true;
  } catch {
    return false;
  }
}

function helpText(topic: string, at: Span, { state }: Compiler): string {
  if (!topic) {
    const names = ChimeraXCommands.map((c) => c.name).join(', ');
    return `ChimeraX commands: ${names}. \`help command\` says more.${helpAdded(state.words, 'chimerax')} ${Beta}`;
  }
  const word = topic.replace(/^~/, '');
  const name = commandNamed(word);
  const c: ChimeraXCommand | undefined = name ? ChimeraXCommandsByName.get(name) : undefined;
  if (c) return `${c.usage}: ${c.summary} Example: ${c.examples[0]}`;
  const added = helpWord(state.words, 'chimerax', word);
  if (added) return added;
  if (name && Object.hasOwn(ChimeraXAdorns, name)) return `${name}: passed over. ${ChimeraXAdorns[name]}`;
  const u = name && ChimeraXUnsupportedByName.get(name);
  if (u) return `${u.name}: ${u.why}${u.hint ? ` ${u.hint}` : ''}`;
  return fail('unknown-command', `'${topic}' is no command read here.`, at, '`help` lists the commands.');
}
