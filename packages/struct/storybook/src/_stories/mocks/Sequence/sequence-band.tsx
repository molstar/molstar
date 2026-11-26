/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The sequence band of the mock: a stand-in for Seq*'s viewer in the band over the canvas (views.md, Sequence band;
// F-SEQ-1 to F-SEQ-7). In the product the document is Seq*'s and the plugin's sequence adapter links it; here the story
// draws letters, tracks and the highlight channels in the picture's own colors (data). The band is only the sequences:
// the followed structure's chains as the Scene's Sequence node chooses them, a block a chain (the complex, as SeqViewSpec
// stacks several sequences); its settings are the node's inspector's. The band lights what the plugin's one hover and the selection say, and says what the pointer is on
// through `hover.set`; past the size gate it works on whole chains (EC-125).

import { derive } from '@molstar/core/reactive';
import { ScrollArea } from '@molstar/ui/components/scroll-area/scroll-area';
import { Show, watch } from '@molstar/ui/dom';
import { type ChainData, HELIX, HOVER, residueColor, SELECTED, type Spot, STRAND } from './sequence-data.js';
import type { BandChain, SequenceMock, Track, TrackKind } from './sequence-model.js';

/** One residue's width in the band (px), and each kind of track's row height. */
const W = 10;
const rowHeights: Record<TrackKind, number> = { ruler: 16, letters: 16, ss: 12, bars: 16, marks: 12 };
const LineLength = 40;
const mono = 'font-family: var(--msui-font-mono); font-size: 12px;';
const mutedXs = 'font-size: var(--msui-text-xs); color: var(--msui-text-muted);';

const confidenceColor = (v: number) => (v > 90 ? '#0053d6' : v > 70 ? '#65cbf3' : v > 50 ? '#ffdb13' : '#ff7d45');

/** The band: the followed structure's chosen chains stacked, a block a chain, each named at its start (SeqViewSpec's
 * several sequences); nothing else: its settings are the Scene's Sequence node's. */
export function SequenceBand(props: { mock: SequenceMock }) {
  const { mock } = props;
  // What the band draws is made again when any of these changes (a new object each time), never on a hover.
  const view = derive([mock.bandChains, mock.style, mock.tracks, mock.letters], (chains, style, tracks) =>
    chains.length ? { chains, style, tracks } : undefined,
  );
  return (
    <div
      data-msui-hover-source=""
      data-mock="band"
      // a sequence scrolls sideways (viewer › Visual language › Layout, L5's exception)
      data-scroll-x=""
      style="display: flex; flex-direction: column; min-width: 0; min-height: 0;"
    >
      <Show when={view}>
        {(v) => (
          <ScrollArea axis="both" edge class="" contentClass="" style="min-width: 0; min-height: 0;">
            <div
              class="msui-block"
              data-mock="chains"
              style="display: grid; grid-template-columns: max-content max-content; column-gap: var(--msui-space-2); row-gap: var(--msui-space-2); padding-block: var(--msui-space-1); width: max-content;"
            >
              {v.style === 'tracks' && !v.tracks.some((t) => t.shown) ? (
                <span style={`${mutedXs} grid-column: 1 / -1;`}>No track is on.</span>
              ) : null}
              {v.chains.map((c) => (
                <>
                  {/* A block's only label: the chain's short name, muted (the band has no label column else). */}
                  <span style={`${mutedXs} line-height: 16px; white-space: nowrap;`} data-mock="chain-label">
                    {c.label}
                  </span>
                  {v.style === 'tracks' ? (
                    <Tracks mock={mock} block={c} tracks={v.tracks} />
                  ) : (
                    <TextLines mock={mock} block={c} />
                  )}
                </>
              ))}
            </div>
          </ScrollArea>
        )}
      </Show>
    </div>
  );
}

// --- What a letter, a bar or a mark looks like ---

function letterColor(mock: SequenceMock, chain: ChainData, i: number): string {
  const scheme = mock.letters.value;
  if (scheme === 'residue') return residueColor(chain.seq[i]);
  if (scheme === 'secondary') return chain.ss[i] === 'H' ? HELIX : chain.ss[i] === 'E' ? STRAND : 'currentColor';
  return 'currentColor';
}

/** The lit residues (or the whole chain) of the shown chain: from the plugin's hover and the selection. */
function litOf(mock: SequenceMock, structure: string, chain: string) {
  const mine = (s: Spot | undefined) => !!s && s.structure === structure && s.chain === chain;
  const hover = mine(mock.hovered.value) ? mock.hovered.value : undefined;
  const selected = mock.selected.value.filter(mine);
  return { hover, selected };
}

// --- Text: the letters in lines ---

function TextLines(props: { mock: SequenceMock; block: BandChain }) {
  const { mock, block } = props;
  const { chain } = block;
  const s = mock.structureById(block.structure);
  const whole = !!s.big;
  const lines = Array.from({ length: Math.ceil(chain.seq.length / LineLength) }, (_, l) => l);
  const spans: HTMLElement[] = [];
  const root = (
    <div
      style="display: grid; gap: 0;"
      onPointerMove={(e: PointerEvent) => {
        const i = (e.target as HTMLElement).closest<HTMLElement>('[data-i]')?.dataset.i;
        mock.hover(
          i === undefined ? undefined : { structure: s.id, chain: chain.id, index: whole ? undefined : Number(i) },
          'sequence',
        );
      }}
      onPointerLeave={() => mock.hover(undefined, 'sequence')}
      onClick={(e: MouseEvent) => {
        const i = (e.target as HTMLElement).closest<HTMLElement>('[data-i]')?.dataset.i;
        if (i !== undefined)
          mock.select({ structure: s.id, chain: chain.id, index: whole ? undefined : Number(i) }, e.shiftKey);
      }}
    >
      {lines.map((l) => (
        <div style="display: flex; align-items: center; height: 16px; white-space: nowrap;">
          <span style={`${mutedXs} width: 32px; flex: none; text-align: right; padding-right: var(--msui-space-2);`}>
            {l * LineLength + 1}
          </span>
          {Array.from({ length: Math.min(LineLength, chain.seq.length - l * LineLength) }, (_, k) => {
            const i = l * LineLength + k;
            const el = (
              <span
                data-i={i}
                style={`${mono} display: inline-block; width: ${W}px; text-align: center; cursor: default;`}
              >
                {chain.seq[i]}
              </span>
            ) as HTMLElement;
            spans[i] = el;
            return el;
          })}
        </div>
      ))}
    </div>
  ) as HTMLElement;
  watch([mock.hovered, mock.selected, mock.letters], () => {
    const lit = litOf(mock, s.id, chain.id);
    const selected = new Set(lit.selected.map((x) => x.index));
    const wholeSelected = lit.selected.some((x) => x.index === undefined);
    spans.forEach((el, i) => {
      const hovered = !!lit.hover && (lit.hover.index === undefined || lit.hover.index === i);
      const picked = wholeSelected || selected.has(i);
      el.style.background = hovered ? HOVER : picked ? SELECTED : '';
      el.style.color = hovered || picked ? '#1b1b1b' : letterColor(mock, chain, i);
    });
  });
  return root;
}

// --- Tracks: the residues across, a row's name in its tooltip ---

function Row(props: { track: Track; chain: ChainData; mock: SequenceMock }) {
  const { track, chain, mock } = props;
  const h = rowHeights[track.kind];
  // A row's name is its tooltip: the band has no label column.
  const base = `position: relative; height: ${h}px; width: ${chain.seq.length * W}px;`;
  const tip = track.label;
  switch (track.kind) {
    case 'ruler':
      return (
        <div style={base} data-tip={tip}>
          {Array.from({ length: Math.floor(chain.seq.length / 10) }, (_, k) => (
            <span
              style={`${mutedXs} position: absolute; left: ${(k * 10 + 9) * W}px; top: 0; line-height: ${h}px; transform: translateX(-50%);`}
            >
              {(k + 1) * 10}
            </span>
          ))}
        </div>
      );
    case 'letters':
      return (
        <div style={`${base} ${mono} line-height: ${h}px; white-space: nowrap;`} data-tip={tip}>
          {Array.from(chain.seq, (a, i) => (
            <span
              data-letter={i}
              style={`display: inline-block; width: ${W}px; text-align: center; color: ${letterColor(mock, chain, i)};`}
            >
              {a}
            </span>
          ))}
        </div>
      );
    case 'ss': {
      const runs: { kind: string; from: number; to: number }[] = [];
      for (let i = 0; i < chain.ss.length; i++) {
        const last = runs[runs.length - 1];
        if (last && last.kind === chain.ss[i]) last.to = i;
        else runs.push({ kind: chain.ss[i], from: i, to: i });
      }
      return (
        <div style={base} data-tip={tip}>
          {runs.map((r) => (
            <div
              style={`position: absolute; left: ${r.from * W + 1}px; width: ${(r.to - r.from + 1) * W - 2}px; top: ${r.kind === 'C' ? 5 : 2}px; height: ${r.kind === 'C' ? 2 : 8}px; border-radius: 2px; ${
                r.kind === 'H'
                  ? `background: ${HELIX};`
                  : r.kind === 'E'
                    ? `background: ${STRAND};`
                    : 'background: currentColor; opacity: 0.35;'
              }`}
            />
          ))}
        </div>
      );
    }
    case 'bars': {
      const conservation = track.id === 'ext:conservation';
      return (
        <div style={base} data-tip={tip}>
          {Array.from(chain.seq, (_, i) => {
            const v = conservation ? chain.conservation[i] : chain.confidence[i] / 100;
            return (
              <div
                style={`position: absolute; left: ${i * W + 1}px; width: ${W - 2}px; bottom: 0; height: ${Math.max(2, v * 14)}px; background: ${conservation ? '#6b8ea8' : confidenceColor(chain.confidence[i])};`}
              />
            );
          })}
        </div>
      );
    }
    case 'marks':
      return (
        <div style={base} data-tip={tip}>
          {Array.from(chain.seq, (_, i) =>
            chain.contacts[i] ? (
              <div
                style={`position: absolute; left: ${i * W + 1}px; width: ${W - 2}px; top: 2px; height: 8px; border-radius: 2px; background: #b07cc6;`}
              />
            ) : null,
          )}
        </div>
      );
  }
}

function Tracks(props: { mock: SequenceMock; block: BandChain; tracks: readonly Track[] }) {
  const { mock, block } = props;
  const { chain } = block;
  const s = mock.structureById(block.structure);
  const whole = !!s.big;
  const hoverBox = (<div />) as HTMLElement;
  const selectedBoxes = (<div />) as HTMLElement;
  const at = (e: MouseEvent): Spot | undefined => {
    const x = e.clientX - content.getBoundingClientRect().left;
    const i = Math.floor(x / W);
    if (i < 0 || i >= chain.seq.length) return undefined;
    return { structure: s.id, chain: chain.id, index: whole ? undefined : i };
  };
  const shown = props.tracks.filter((x) => x.shown);
  const content = (
    <div
      style={`position: relative; width: ${chain.seq.length * W}px;`}
      onPointerMove={(e: PointerEvent) => mock.hover(at(e), 'sequence')}
      onPointerLeave={() => mock.hover(undefined, 'sequence')}
      onClick={(e: MouseEvent) => mock.select(at(e), e.shiftKey)}
    >
      {hoverBox}
      {selectedBoxes}
      {shown.map((t) => (
        <Row track={t} chain={chain} mock={mock} />
      ))}
    </div>
  ) as HTMLElement;
  watch([mock.hovered, mock.selected], () => {
    const lit = litOf(mock, s.id, chain.id);
    const box = (index: number | undefined) =>
      index === undefined ? `left: 0; width: ${chain.seq.length * W}px;` : `left: ${index * W}px; width: ${W}px;`;
    hoverBox.style.cssText = lit.hover
      ? `position: absolute; top: 0; bottom: 0; ${box(lit.hover.index)} background: ${HOVER}; opacity: 0.4; pointer-events: none;`
      : 'display: none;';
    selectedBoxes.replaceChildren(
      ...lit.selected.map((x) => {
        const d = document.createElement('div');
        d.style.cssText = `position: absolute; top: 0; bottom: 0; ${box(x.index)} background: ${SELECTED}; opacity: 0.4; pointer-events: none;`;
        return d;
      }),
    );
  });
  return (
    <div style="min-width: 0;" data-mock="tracks">
      {content}
    </div>
  );
}
