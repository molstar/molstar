/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { fail, nearest, ScriptError } from '../diagnostics.js';
import type { DialectImpl, Unit } from '../dialect.js';
import type { Compiler } from '../table.js';
import { pymolColor } from '../colors.js';
import { asSelection, pymolSelection } from '../selection.js';
import { helpAdded, helpWord, unknownCommandHint } from '../words.js';
import { PymolArgs } from './args.js';
import { PymolCommands, PymolCommandsByName, compilePymolCall } from './commands.js';
import { type PymolArg, type PymolCall, splitPymol, unquote } from './tokenizer.js';
import { PymolUnsupportedByName } from './unsupported.js';

// PyMOL as a dialect (_spec §3.1): its lines split into calls, each looked up in the table, else in the list of
// commands Mol* does not do, else unknown.

interface PymolUnit extends Unit {
  readonly call: PymolCall;
}

export const PymolDialect: DialectImpl = {
  id: 'pymol',
  commands: PymolCommands,
  selection: pymolSelection,
  color: pymolColor,
  split(text) {
    const { calls, diagnostics } = splitPymol(text);
    const units: PymolUnit[] = calls.map((call) => ({ name: call.name, at: call.at, source: call.source, call }));
    return { units, diagnostics };
  },
  includeOf(unit) {
    const { call } = unit as PymolUnit;
    // `@file.pml`, and `load file.pml` (PyMOL runs a .pml it loads).
    if (call.name.startsWith('@')) return { name: call.name.slice(1), at: call.at };
    const first = call.args[0];
    if (call.name === 'load' && first && !first.key && /\.pml$/i.test(unquote(first.text))) {
      return { name: unquote(first.text), at: call.at };
    }
    return undefined;
  },
  has: (name) =>
    ['help', 'python'].includes(name.toLowerCase()) ||
    PymolCommandsByName.has(name) ||
    PymolCommandsByName.has(name.toLowerCase()),
  args(unit, params, c) {
    const args = new PymolArgs((unit as PymolUnit).call, params, c);
    return new Map(
      params.filter((p) => args.has(p.name)).map((p) => [p.name, { text: args.text(p.name), at: args.at(p.name) }]),
    );
  },
  compile(unit, c) {
    const { call } = unit as PymolUnit;
    const name = call.name;
    if (name === 'help') {
      const topic = call.args[0] ? unquote(call.args[0].text) : '';
      return [{ kind: 'print', text: helpText(topic, call.nameAt, c) }];
    }
    const command = PymolCommandsByName.get(name) ?? PymolCommandsByName.get(name.toLowerCase());
    if (command) {
      const unquoted = call.args.findIndex((a) => /^chimerax:/i.test(a.text));
      const after = call.args.slice(unquoted + 1).filter((a) => !a.key && !/^["']?chimerax:/i.test(a.text));
      // (a # ends PyMOL's line, a comma its argument: what is left would be fewer atoms, in silence)
      if (unquoted >= 0 && (after.length || call.cut)) {
        const { line } = inQuotes(call, call.args[unquoted]);
        fail('selection', "Put ChimeraX's selection in quotes.", call.args[unquoted].at, `Write ${line}`);
      }
      try {
        return compilePymolCall(call, command, c);
      } catch (e) {
        const said = e instanceof ScriptError && ofChimeraX(call, c);
        if (!said) throw e;
        const { code, message, at } = e.diagnostic;
        return fail(code, message, at, said);
      }
    }
    const head = name.split('.')[0].toLowerCase();
    const unsupported = PymolUnsupportedByName.get(name.toLowerCase()) ?? PymolUnsupportedByName.get(head);
    if (unsupported) {
      return fail('unsupported', `PyMOL’s ${unsupported.name}: ${unsupported.why}`, call.nameAt, unsupported.hint);
    }
    const selection = asSelection(name, 'pymol', c.state, call.nameAt);
    if (selection) fail('unknown-command', `PyMOL has no command '${name}'.`, call.nameAt, selection);
    const near = nearest(name, [
      ...(c.state.words?.commands('pymol') ?? []).map((w) => w.name),
      ...PymolCommandsByName.keys(),
    ]);
    return fail('unknown-command', `PyMOL has no command '${name}'.`, call.nameAt, unknownCommandHint(name, near));
  },
};

/** A command with all from an argument on in quotes, as one ChimeraX selection. */
function inQuotes(call: PymolCall, from: PymolArg): { readonly text: string; readonly line: string } {
  const start = from.at.from - call.at.from;
  const rest = `${call.source.slice(start)}${call.cut ?? ''}`.trim();
  const text = unquote(rest).replace(/^chimerax:\s*/i, '');
  const quote = text.includes('"') ? "'" : '"';
  return { text, line: `${call.source.slice(0, start)}${quote}chimerax: ${text}${quote}` };
}

/** What to write where a command that does not read has ChimeraX's selection (`select /A:45,46`) in it. */
function ofChimeraX(call: PymolCall, { state }: Compiler): string | undefined {
  for (const a of call.args) {
    if (a.key || !/[#/:@]/.test(a.text) || /chimerax:/i.test(a.text)) continue;
    const { text, line } = inQuotes(call, a);
    if (state.words?.readsAsChimeraX(text)) return `This is ChimeraX's: write ${line}`;
  }
  return undefined;
}

function helpText(topic: string, at: { from: number; to: number }, { state }: Compiler): string {
  if (!topic) {
    return `PyMOL commands: ${PymolCommands.map((c) => c.name).join(', ')}. \`help command\` says more.${helpAdded(state.words, 'pymol')}`;
  }
  const c = PymolCommandsByName.get(topic.toLowerCase());
  if (c) return `${c.usage}: ${c.summary}${c.examples.length ? ` Example: ${c.examples[0]}` : ''}`;
  const added = helpWord(state.words, 'pymol', topic);
  if (added) return added;
  const u = PymolUnsupportedByName.get(topic.toLowerCase());
  if (u) return `${u.name}: ${u.why}${u.hint ? ` ${u.hint}` : ''}`;
  return fail('unknown-command', `PyMOL has no command '${topic}'.`, at, '`help` lists the commands.');
}
