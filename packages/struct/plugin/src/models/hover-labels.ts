/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The label-line registry (plugin › Interaction › Labels): one registry of providers (`StructFeature.labels`) for the
// 3D label, a host's tooltip and Seq*'s hover card. A line says its format (`text`, `html` of inline tags, `markdown`);
// a format the host left out is shown as its text. Lines are made for the hovered target only, when read; a provider
// past `config.interaction.labels.budgetMs` three hovers in a row is off for the session (`struct.label.slow`), the core's
// never. A line that was made is shown: its time is spent, and a busy machine's first hover would lose the residue.

import { decodeHtmlEntities } from '@molstar/core/util/html-entities';
import type { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { InteractionSurface } from '../events/types.js';
import type { InteractionConfig, LabelFormat } from '../events/config.js';
import { codeMessage } from '../reporting/codes.js';
import type { StructIssue } from '../reporting/log.js';
import type { Ref, ResolvedTarget } from '../selection/types.js';

/** A hover label line: its text in its format; parts a view lays out as a table. */
export interface LabelLine {
  readonly text: string;
  /**
   * What `text` is: `text` (the default) shown as it is; `html` inline markup (`b`, `strong`, `i`, `em`, `sub`, `sup`,
   * `small`, `br`; the provider escapes the data it puts in, `escapeHtml`; a view shows `lineText`, never `innerHTML`);
   * `markdown` several lines through `Markdown`, links inert. A host may narrow the formats
   * (`config.interaction.labels.formats`).
   */
  readonly format?: LabelFormat;
  readonly parts?: readonly { readonly label: string; readonly value: string }[];
  readonly tone?: 'normal' | 'muted' | 'warning';
}

export interface LabelContext {
  /** The numbering a person reads (`config.targets.numbering`). */
  readonly numbering: 'auth' | 'label';
  /** The surface the hover came from. */
  readonly surface: InteractionSurface;
  /** The engine's atoms of the target in a structure (its first by default), made on request. */
  loci(ref?: Ref): StructureElement.Loci | undefined;
}

/** A hover label line (`StructFeature.labels`): the 3D label and Seq*'s card read the same registry. */
export interface LabelProvider {
  /** 'core.residue', 'ext:pdbe.validation'. */
  readonly id: string;
  /** Higher first; per id `config.interaction.labels.priority`. */
  readonly priority?: number;
  /** Lines of one group merge into one ("Validation: 2 issues"). */
  readonly group?: string;
  /** The core's run at once; an extension's are read after `config.interaction.labels.delayMs.extensions`. */
  readonly core?: boolean;
  line(target: ResolvedTarget, ctx: LabelContext): LabelLine | undefined;
}

const Escapes: Record<string, string> = { '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' };

/** Data put into an `html` line: text, never markup (a name, a chain id). */
export function escapeHtml(text: string): string {
  return text.replace(/[&<>"']/g, (c) => Escapes[c]);
}

/** A line as plain text: an `html` line's tags dropped and its references decoded; `text` and `markdown` as written. */
export function lineText(line: LabelLine): string {
  if (line.format !== 'html') return line.text;
  return decodeHtmlEntities(line.text.replace(/<br\s*\/?>/gi, ' ').replace(/<\/?[a-zA-Z][^<>]*>/g, ''));
}

/** Slow hovers in a row that turn a provider off for the session. */
const SlowInARow = 3;

export class LabelRegistry {
  readonly #providers: LabelProvider[];
  readonly #slow = new Map<string, number>();
  readonly #off = new Set<string>();
  readonly #said = new Set<string>();

  constructor(
    providers: readonly LabelProvider[],
    private readonly config: InteractionConfig['interaction']['labels'],
    private readonly report: (issue: StructIssue) => void,
    private readonly now: () => number = () => performance.now(),
  ) {
    const priority = (p: LabelProvider) => config.priority[p.id] ?? p.priority ?? 0;
    // stable: equal priorities keep the composed order
    this.#providers = providers
      .map((p, i) => [p, i] as const)
      .sort((a, b) => priority(b[0]) - priority(a[0]) || a[1] - b[1])
      .map(([p]) => p);
  }

  /** The composed providers, highest first. */
  get providers(): readonly LabelProvider[] {
    return this.#providers;
  }

  /** Providers off for the session (three slow hovers in a row). */
  get off(): ReadonlySet<string> {
    return this.#off;
  }

  /** The lines for a target, highest first; a group's lines merged; formats the host left out as their text. */
  lines(target: ResolvedTarget, ctx: LabelContext, which: 'all' | 'core' = 'all'): LabelLine[] {
    const out: LabelLine[] = [];
    const groups = new Map<string, { at: number; lines: LabelLine[] }>();
    const budget = this.config.budgetMs;
    for (const p of this.#providers) {
      if (this.#off.has(p.id) || (which === 'core' && !p.core)) continue;
      const t0 = this.now();
      let line: LabelLine | undefined;
      try {
        line = p.line(target, ctx);
      } catch (e) {
        this.#once(p.id, 'struct.label.threw', { id: p.id, message: e instanceof Error ? e.message : String(e) });
        continue;
      }
      if (!p.core && this.now() - t0 > budget) {
        const n = (this.#slow.get(p.id) ?? 0) + 1;
        this.#slow.set(p.id, n);
        if (n >= SlowInARow) {
          this.#off.add(p.id);
          this.#once(p.id, 'struct.label.slow', { id: p.id, budget, times: n }, 'warning');
        }
      } else this.#slow.delete(p.id);
      if (!line) continue;
      line = this.#narrow(line);
      if (p.group === undefined) {
        out.push(line);
        continue;
      }
      const g = groups.get(p.group);
      if (g) g.lines.push(line);
      else {
        groups.set(p.group, { at: out.length, lines: [line] });
        out.push(line);
      }
    }
    for (const [name, g] of groups) {
      if (g.lines.length < 2) continue;
      const tone = g.lines.some((l) => l.tone === 'warning') ? 'warning' : g.lines[0].tone;
      out[g.at] = {
        text: `${name}: ${g.lines.map(lineText).join('; ')}`,
        ...(tone ? { tone } : {}),
      };
    }
    return out;
  }

  /** A line in a format the host left out: its text. */
  #narrow(line: LabelLine): LabelLine {
    const format = line.format ?? 'text';
    if (this.config.formats.includes(format)) return line;
    return { ...line, text: lineText(line), format: 'text' };
  }

  #once(id: string, code: 'struct.label.slow' | 'struct.label.threw', values: object, severity: 'warning' = 'warning') {
    if (this.#said.has(`${code}|${id}`)) return;
    this.#said.add(`${code}|${id}`);
    this.report({ code, severity, message: codeMessage(code, values as Record<string, unknown>), source: id });
  }
}
