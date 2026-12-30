/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The app the guide builds: a page for a biology class about what holds retinoic acid in its protein (1CBS). Live, said
// in parts (`lesson.ts`); each slide asks for a state of it, and it goes there from wherever it is.

import { State } from '@molstar/core/reactive';
import { createMount } from '@molstar/struct-viewer/mount';
import { mountSequence } from '@molstar/struct-viewer/mount-sequence';
import { type Part, Parts, type Place, type View } from '@molstar/parts-extension';
import { Sequence } from '@molstar/struct-plugin/default';
import { type PictureOf, pictureOf } from './lesson.js';

/** The lesson, a step after another: its reader goes through them by name, or with Next. */
export const Steps = [
  { id: 'carrier', name: 'The carrier' },
  { id: 'pocket', name: 'The pocket' },
  { id: 'water', name: 'The water' },
  { id: 'chain', name: 'The chain' },
  { id: 'quiz', name: 'Your turn' },
] as const;
export type StepId = (typeof Steps)[number]['id'];

export interface AppState extends Pick<PictureOf, 'named' | 'wrong' | 'look' | 'bare'> {
  readonly step: StepId;
  /** The last step made so far: the guide builds the lesson step by step. */
  readonly made: StepId;
  /** The sequence from the first step on, not only where a step needs it. */
  readonly sequence?: boolean;
  /** A student's question: what else holds the water, or why another paper says 112. */
  readonly asked?: 'water' | 'number';
  /** The lesson's note for an agent that is asked about it, open. */
  readonly note?: boolean;
}

export interface Holder {
  readonly name: string;
  readonly resi: number;
  readonly how: string;
  readonly distance: string;
  /** Where it stands in the chain. */
  readonly place: string;
}

/** Measured in the file: from the acid's oxygens O1 and O2 to the nearest atom. */
export const Holders: readonly Holder[] = [
  { name: 'Tyr 134', resi: 134, how: 'touches the acid', distance: '2.6 Å', place: '134th' },
  { name: 'Arg 132', resi: 132, how: 'touches the acid', distance: '2.7 Å', place: '2 before it' },
  { name: 'Arg 111', resi: 111, how: 'reaches it through a water', distance: '2.7 + 3.0 Å', place: '21 before that' },
];

/** Whether the letters are under the picture. */
export const hasSequence = (s: AppState) => !!s.sequence || s.step === 'chain' || s.step === 'quiz';

export type Answer = { readonly right: boolean; readonly text: string } | undefined;

const Off = { name: 'off', params: {} };
/** The lesson has no use for the axes and the scale. */
const NoMarks = { overrides: { device: { cameraHelper: { axes: Off, scale: Off } } } };

/** The lesson as a surface of the plugin's hover, and who marks in it. */
const Lesson = 'lesson';

function nameOf(at: Place | undefined) {
  if (!at) return '';
  const { name = '' } = at;
  if (name === 'REA') return 'Retinoic acid';
  if (name === 'HOH') return 'Water';
  return `${name[0]}${name.slice(1).toLowerCase()} ${at.residue}`;
}

export class PocketApp {
  readonly answer = new State<Answer>(undefined);
  /** What the pointer is on, in the picture or the sequence, in the lesson's words. */
  readonly named = new State('');
  /** What Mol* says of the picture's parts, for who builds the page. */
  readonly said = new State<readonly string[]>([]);
  /** What is in the picture, as text: for an agent, which does not see it. */
  readonly text = new State('');
  /** The reader has turned or moved the picture: the way back shows. */
  readonly turned = new State(false);
  /** Where the step is seen from, as the reader took hold of it. */
  private from: Promise<unknown> | undefined;
  private readonly view: View<Part>;
  private band: { dispose(): void } | undefined;
  private shown: AppState | undefined;
  private gone = false;

  constructor(
    stage: HTMLElement,
    private readonly bandHost: HTMLElement,
    file: string,
  ) {
    // (the entry's file from this server: the guide needs no network)
    const mount = createMount([Parts], {
      features: [Sequence],
      config: { data: { entries: { pdb: { url: file } } }, settings: NoMarks } as never,
    });
    this.view = mount(stage, undefined, {
      readAs: 'host',
      name: 'Retinoic acid in its carrier protein',
      // (the lesson has its own, over the sequence too)
      tooltip: false,
      guide: true,
    });
    this.listen(this.view, this);
    stage.addEventListener(
      'pointerdown',
      () => {
        if (this.turned.value || this.gone) return;
        this.from = this.view.plugin.then(async (p) => {
          const r = await p?.commands.run('camera.snapshot', {});
          return r?.ok ? r.value : undefined;
        });
      },
      true,
    );
    stage.addEventListener('pointermove', (e) => {
      if (e.buttons && this.from) this.turned.set(true);
    });
  }

  /** The picture as the step showed it. */
  async turnBack() {
    const camera = await this.from;
    this.turned.set(false);
    if (camera && !this.gone) (await this.view.plugin)?.commands.run('camera.set', { camera, durationMs: 400 });
  }

  private listen(view: View<Part>, lesson: PocketApp) {
    // #region click
    view.on('click', ({ at }) => {
      if (at) lesson.clicked(at);
    });
    view.on('hover', ({ at }) => {
      lesson.named.set(nameOf(at));
    });
    // #endregion
  }

  /** The app as a slide wants it. The last one asked for wins. */
  async show(state: AppState) {
    this.shown = state;
    this.from = undefined;
    this.turned.set(false);
    this.answer.set(undefined);
    this.text.set('');
    const { step, asked } = state;
    const r = await this.view.update(
      pictureOf({ ...state, pocket: step !== 'carrier', angle: step === 'water', also: asked === 'water' }),
    );
    if (this.gone || r.overtaken) return;
    this.said.set(r.issues.map(({ message, hint }) => (hint ? `${message}. ${hint}` : message)));
    const text = await this.view.describe();
    if (this.gone || this.shown !== state) return;
    this.text.set(text);
    if (!hasSequence(state)) {
      this.band?.dispose();
      this.band = undefined;
    } else if (!this.band) this.band = this.withSequence(this.view, this.bandHost);
    // one residue in the picture and in the sequence: a mark, not a color of either
    const { commands } = (await this.view.plugin)!;
    if (asked === 'number') await commands.run('highlight.mark', { owner: Lesson, target: 'resi 111 and polymer' });
    else await commands.run('highlight.unmark', { owner: Lesson });
  }

  private withSequence(view: View<Part>, element: HTMLElement) {
    // #region sequence
    const sequence = mountSequence(element, view);
    // #endregion
    return sequence;
  }

  private clicked(at: Place) {
    if (this.shown?.step === 'quiz' && at.residue !== undefined) this.answerWith(at.residue, at.name);
  }

  /** By a click on the picture, or by the row of the list (a keyboard's way). */
  answerWith(resi: number, name = '') {
    const known = Holders.find((h) => h.resi === resi);
    this.answer.set(
      resi === 111
        ? { right: true, text: 'Yes. Arg 111 never touches the acid: a water sits between them and holds on to both.' }
        : known
          ? { right: false, text: `${known.name} touches the acid itself, ${known.distance} away. Look for the water.` }
          : resi === 309
            ? { right: false, text: 'That is the water. Which residue is on its other side?' }
            : name === 'REA'
              ? { right: false, text: 'That is retinoic acid itself. Follow the dashed line from its end.' }
              : { right: false, text: `That is ${name} ${resi}. Follow the dashed lines from the acid.` },
    );
  }

  /** A row or a button of the lesson pointed at: its residue lights up in the picture and the sequence. */
  point(resi: number | undefined) {
    if (!this.shown || this.gone) return;
    const target = resi === undefined ? null : `resi ${resi} and polymer`;
    void this.view.plugin.then((p) => p?.commands.run('hover.set', { surface: Lesson, target }));
  }

  dispose() {
    this.gone = true;
    this.band?.dispose();
    void this.view.dispose();
  }
}
