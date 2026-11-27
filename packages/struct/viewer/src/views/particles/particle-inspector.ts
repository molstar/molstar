/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A particle list's inspector as data (viewer › Particles › Inspector), headless, the chunk Scene loads at the first
// open of a list's or a cell's inspector: its facts as plain rows, its targets (each with its source and state, the
// picked one's source field: a PDB id or a URL, or a file), its source form (the format's read params), its tiles' and
// its playback's forms; a cell's color and opacity. Every edit is a command run as the person's: a target's source
// `particles.set-targets`, the source form `particles.set-source`, each one step.

import { derive, listen, type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import type { Ref, StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { ParticleListForms, ParticleListInfo, ParticleTargetInfo } from '@molstar/struct-plugin/default';
import { ModeOptions } from '../trajectory/frames.js';
import { particlesOf } from './scene-particles.js';

export interface ParticleInspectorHost {
  readonly plugin: StructPlugin;
  run(id: string, args?: object, options?: { gesture?: string }): Promise<StructResult>;
  /** The first targets shown before Show all (default 8, EC-35). */
  readonly showAllAfter?: number;
}

let gestures = 0;

/**
 * A press in a form (a slider's drag): its runs carry one gesture, so the command's `coalesce` makes them one step.
 * The view begins it at the press and ends it at the release.
 */
export class FormGesture {
  #id: string | undefined;
  begin() {
    this.#id = `particle-inspector:${++gestures}`;
  }
  end() {
    this.#id = undefined;
  }
  /** The run's options while a press lasts. */
  get options(): { gesture: string } | undefined {
    return this.#id ? { gesture: this.#id } : undefined;
  }
}

/** The formats in people's words. */
const FormatWords: Readonly<Record<string, string>> = {
  star: 'RELION STAR',
  tbl: 'Dynamo table',
  ndjson: 'CryoET Data Portal',
  em: 'Artiatomi EM',
  simularium: 'Simularium',
  mmcif: 'mmCIF assembly',
  mspk: 'Particle pack',
};

const count = (n: number) => n.toLocaleString('en-US');
const num = (n: number) => (Number.isInteger(n) ? count(n) : `${Number(n.toPrecision(3))}`);

/**
 * A list's facts as plain rows (F-PART-8): a kind it has none of is left out (no "Fibers: none"): the facts say what
 * the list holds, the types it cannot have say why where they are offered.
 */
export function listFactRows(l: ParticleListInfo): { label: string; value: string }[] {
  const some = (label: string, n: number) => (n ? [{ label, value: count(n) }] : []);
  return [
    { label: 'Particles', value: l.tiled ? `${count(l.count)} drawn` : count(l.count) },
    { label: 'Format', value: FormatWords[l.format] ?? l.format },
    ...(l.orientations ? [{ label: 'Orientations', value: 'yes' }] : []),
    ...some('Entities', l.entities),
    ...some('Compartments', l.compartments),
    ...some('Fibers', l.fibers),
    ...l.attributes.map((a) => ({ label: a.label, value: `${num(a.min)} – ${num(a.max)}` })),
    ...(l.cell ? [{ label: 'Cell', value: `${l.cell.size.map(num).join(' × ')} Å` }] : []),
  ];
}

/** A target's source in a row's words: "from the file", "4V4Q · PDB", the file's name, the URL. */
export function targetSourceText(t: ParticleTargetInfo): string {
  switch (t.source.kind) {
    case 'format':
      return 'from the file';
    case 'pdb':
      return `${t.source.label} · PDB`;
    default:
      return t.source.label;
  }
}

/**
 * A target's line under its name: its source, and for a failed one why ("not read from 4V4Q · PDB": the engine read
 * nothing from that source and kept the file's own, EC-373).
 */
export function targetLineText(t: ParticleTargetInfo): string {
  const source = targetSourceText(t);
  return t.state === 'failed' ? `Not read from ${source === 'from the file' ? 'the file' : source}` : source;
}

/** What the source field holds: a PDB id (four characters, a digit first) or a URL. */
export const isPdbId = (text: string) => /^[1-9][a-z0-9]{3}$/i.test(text.trim());

const tilesParams = {
  follow: PD.Boolean(true, { label: 'Follow the camera' }),
  budget: PD.Numeric(0, { min: 0, step: 1 }, { label: 'Particles per step', description: '0: no limit' }),
  maxParticles: PD.Numeric(0, { min: 0, step: 1 }, { label: 'Draw at most', description: '0: no cap' }),
  occlusion: PD.Boolean(true, { label: 'Occlusion' }),
};
const playbackParams = {
  mode: PD.Select<string>('loop', ModeOptions, { label: 'Mode' }),
  secondsPerPass: PD.Numeric(5, { min: 0.1, max: 600, step: 0.1 }, { label: 'Seconds per pass' }),
};

/** One list's inspector: what the view draws while the list is picked. */
export class ParticleListInspector {
  readonly info: ReadonlyState<ParticleListInfo | undefined>;
  readonly facts: ReadonlyState<readonly { label: string; value: string }[]>;
  readonly targets: ReadonlyState<readonly ParticleTargetInfo[]>;
  /** The targets shown: the first few until Show all (EC-35). */
  readonly shown: ReadonlyState<readonly ParticleTargetInfo[]>;
  readonly showAll = new State(false);
  /** The picked target's id (the first by default): its source is the field's. */
  readonly #picked = new State<number | undefined>(undefined);
  readonly picked: ReadonlyState<ParticleTargetInfo | undefined>;
  /** The source field's text. */
  readonly text = new State('');
  /** A list read by tiles: its targets are its pack's (no field). */
  readonly blocked: ReadonlyState<boolean>;
  /** The forms, once read (`particles.read-list`). */
  readonly source = new State<ParamsFormModel | undefined>(undefined);
  readonly tiles = new State<ParamsFormModel<typeof tilesParams> | undefined>(undefined);
  readonly playback = new State<ParamsFormModel<typeof playbackParams> | undefined>(undefined);
  /** The last read (tests and the view await it). */
  reading: Promise<void> = Promise.resolve();
  /** A press in the forms: one step for a drag. */
  readonly gesture = new FormGesture();
  #definition: PD.Params | undefined;
  #reads = 0;
  readonly #stop: (() => void)[] = [];
  #disposed = false;

  constructor(
    private readonly host: ParticleInspectorHost,
    readonly ref: Ref,
  ) {
    const lists = particlesOf(host.plugin) ?? new State<readonly ParticleListInfo[]>([]);
    this.info = derive(lists, (ls) => ls.find((l) => l.ref === ref));
    this.facts = derive(this.info, (l) => (l ? listFactRows(l) : []));
    this.targets = derive(
      this.info,
      (l) => l?.targets ?? [],
      (a, b) => a === b,
    );
    const after = host.showAllAfter ?? 8;
    this.shown = derive([this.targets, this.showAll], (ts, all) => (all ? ts : ts.slice(0, after)));
    this.picked = derive([this.targets, this.#picked], (ts, id) => ts.find((t) => t.id === id) ?? ts[0]);
    this.blocked = derive(this.info, (l) => !!l?.tiled);
    // the field follows the picked target's source (a PDB id or a URL given before), until the person types
    this.#stop.push(listen(this.picked, () => this.text.set(this.#fieldOf(this.picked.value))));
    this.text.set(this.#fieldOf(this.picked.value));
    // the forms read again when the list is read again or its targets move (an edit, an undo), not at each frame
    const read = derive(
      this.info,
      (l) => l,
      (a, b) => a?.targets === b?.targets && a?.count === b?.count && a?.tiled === b?.tiled,
    );
    this.#stop.push(listen(read, () => void this.read()));
    this.reading = this.read();
  }

  #fieldOf(t: ParticleTargetInfo | undefined) {
    return t && (t.source.kind === 'pdb' || t.source.kind === 'url') ? t.source.label : '';
  }

  pick(id: number) {
    this.#picked.set(id);
  }

  /** The picked target from the field: a PDB id or a URL (`particles.set-targets`, one step). */
  async setSource(): Promise<StructResult | undefined> {
    const t = this.picked.value;
    const text = this.text.value.trim();
    if (!t || !text) return undefined;
    const source = isPdbId(text) ? { pdb: text.toUpperCase() } : { url: text };
    return this.host.run('particles.set-targets', { ref: this.ref, targets: [{ target: t.id, source }] });
  }

  /** The picked target from a file (Open file…). */
  async openFile(file: { name: string; arrayBuffer(): Promise<ArrayBuffer> }): Promise<StructResult | undefined> {
    const t = this.picked.value;
    if (!t) return undefined;
    const bytes = new Uint8Array(await file.arrayBuffer());
    return this.host.run('particles.set-targets', {
      ref: this.ref,
      targets: [{ target: t.id, source: { file: { name: file.name, bytes } } }],
    });
  }

  /** The picked target back to the format's own. */
  reset(): Promise<StructResult> | undefined {
    const t = this.picked.value;
    if (!t || t.source.kind === 'format') return undefined;
    return this.host.run('particles.set-targets', { ref: this.ref, targets: [{ target: t.id, source: null }] });
  }

  /** The forms' values again (`particles.read-list`): a new definition, a new source form. */
  async read(): Promise<void> {
    const seq = ++this.#reads;
    if (!this.info.value) return;
    const commands = this.host.plugin.commands as unknown as {
      run(id: string, args: object): Promise<StructResult<ParticleListForms>>;
    };
    const r = await commands.run('particles.read-list', { ref: this.ref });
    if (seq !== this.#reads || this.#disposed || !r.ok || !r.value) return;
    const forms = r.value;
    const src = forms.source;
    if (src && src.definition !== this.#definition) {
      this.#definition = src.definition;
      this.source.set(
        new ParamsFormModel(src.definition, src.params as never, {
          onChange: (v, changed) =>
            void this.host.run(
              'particles.set-source',
              { ref: this.ref, params: { [changed]: (v as Record<string, unknown>)[changed] } },
              this.gesture.options,
            ),
        }),
      );
    } else if (src) this.source.value?.load(src.params as never);
    if (forms.tiles) {
      if (!this.tiles.value) {
        this.tiles.set(
          new ParamsFormModel(tilesParams, forms.tiles, {
            onChange: (v, changed) =>
              void this.host.run('particles.set-tiles', { ref: this.ref, [changed]: v[changed] }, this.gesture.options),
          }),
        );
      } else this.tiles.value.load(forms.tiles);
    }
    if (this.info.value?.frames) {
      if (!this.playback.value) {
        this.playback.set(
          new ParamsFormModel(playbackParams, forms.playback, {
            onChange: (v, changed) =>
              void this.host.run('particles.set-options', { ref: this.ref, [changed]: v[changed] }),
          }),
        );
      } else this.playback.value.load(forms.playback);
    }
  }

  dispose() {
    this.#disposed = true;
    for (const stop of this.#stop) stop();
  }
}

/** A unit cell's color and opacity (`particles.set-unit-cell` on its list). */
const cellParams = (color: number) => ({
  color: PD.Color(color as never, { label: 'Color' }),
  opacity: PD.Numeric(100, { min: 0, max: 100, step: 1 }, { label: 'Opacity' }),
});

export class ParticleCellInspector {
  /** A press in the form: one step for a drag. */
  readonly gesture = new FormGesture();
  readonly form: ParamsFormModel<ReturnType<typeof cellParams>>;

  constructor(
    private readonly host: ParticleInspectorHost,
    readonly list: Ref,
    values: { color: number; opacity: number },
  ) {
    this.form = new ParamsFormModel(
      cellParams(values.color),
      { color: values.color as never, opacity: Math.round(values.opacity * 100) },
      {
        onChange: (v, changed) =>
          void this.host.run(
            'particles.set-unit-cell',
            changed === 'color' ? { ref: list, color: v.color as number } : { ref: list, opacity: v.opacity / 100 },
            this.gesture.options,
          ),
      },
    );
  }

  /** The cell's params as read again. */
  follow(values: { color: number; opacity: number }) {
    this.form.load({ color: values.color as never, opacity: Math.round(values.opacity * 100) });
  }
}
