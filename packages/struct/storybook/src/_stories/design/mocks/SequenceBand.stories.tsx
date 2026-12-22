/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Mock: the sequence band, as built. The seamless join to the canvas (no active border), the navigation in one row (each
// chain's name at its block's start, the residue numbers between, dropped where a block is too narrow), the rail always
// shown, the tracks in wells, a large assembly (identical copies as one block), the hover label. Drawn, not Seq*'s parts:
// the stories' package does not depend on Seq*, and a mock adds no dependency; the drawing follows Seq*'s wells.
// Residue and secondary-structure colors are data (they keep their values in every theme).

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import type { Child } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { ViewRow } from '@molstar/ui/components/view/row';
import { ViewStack } from '@molstar/ui/components/view/blocks';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Docked, MockPage, Molecule, mocks, Place, Stage, View } from './support.js';

const meta: Meta = { title: 'Viewer/Design/Mocks/Sequence band', parameters: { layout: 'fullscreen' } };
export default meta;
type Story = StoryObj;

/** The band's own looks (proposed: Seq*'s, in the band), on the canvas's ink; data colors in the SVGs. */
const bandStyles = `
struct-mocks-root .mk-band { display: grid; gap: var(--msui-space-1); padding: var(--msui-space-2) var(--msui-space-3) var(--msui-space-1); min-width: 0; }
struct-mocks-root .mk-band[data-join="border"] { box-shadow: inset 0 -2px 0 var(--msui-focus); }
struct-mocks-root .mk-band-row { display: flex; gap: 3px; min-width: 0; }
struct-mocks-root .mk-band-row > * { flex: var(--n) 1 0; min-width: 2px; }
struct-mocks-root .mk-band-well { padding: 3px; border-radius: var(--msui-radius-md); background: color-mix(in oklab, var(--msui-text), transparent 92%); }
struct-mocks-root .mk-band-cell { position: relative; height: var(--msui-leading-xs); container-type: inline-size; overflow: hidden; font-size: var(--msui-text-xs); line-height: var(--msui-leading-xs); }
struct-mocks-root .mk-band-chain { position: absolute; inset-inline-start: 0; font-weight: var(--msui-weight-strong); white-space: nowrap; }
struct-mocks-root .mk-band-more { color: var(--msui-text-muted); font-weight: var(--msui-weight-regular); }
struct-mocks-root .mk-band-tick { position: absolute; transform: translateX(-50%); color: var(--msui-text-subtle); font-family: var(--msui-font-mono); white-space: nowrap; }
@container (width < 18px) { struct-mocks-root .mk-band-chain:not([data-today]) { display: none; } }
@container (width < 72px) { struct-mocks-root .mk-band-more { display: none; } }
@container (width < 140px) { struct-mocks-root .mk-band-tick { display: none; } }
@container (width < 280px) { struct-mocks-root .mk-band-tick[data-minor] { display: none; } }
struct-mocks-root .mk-band-rail { position: relative; height: 10px; }
struct-mocks-root .mk-band-rail::before { content: ""; position: absolute; inset-inline: 0; top: 4px; height: 2px; border-radius: 1px; background: var(--msui-line-strong); }
struct-mocks-root .mk-band-rail[data-faint]::before { background: var(--msui-line); height: 1px; }
struct-mocks-root .mk-band-thumb { position: absolute; top: 3px; height: 4px; border-radius: 2px; background: var(--msui-text-subtle); }
struct-mocks-root .mk-band-thumb::before, struct-mocks-root .mk-band-thumb::after { content: ""; position: absolute; top: -3px; width: 10px; height: 10px; border-radius: 50%; background: var(--msui-surface-raised); box-shadow: inset 0 0 0 2px var(--msui-text-subtle); }
struct-mocks-root .mk-band-thumb::before { left: -5px; }
struct-mocks-root .mk-band-thumb::after { right: -5px; }
struct-mocks-root .mk-band-rail[data-hover] .mk-band-thumb { background: var(--msui-text-muted); }
struct-mocks-root .mk-band-rail[data-faint] .mk-band-thumb { display: none; }
struct-mocks-root .mk-band-track { display: block; width: 100%; height: 12px; }
struct-mocks-root .mk-band-split { flex: none; height: 6px; cursor: row-resize; }
struct-mocks-root .mk-band-split[data-hover] { background: linear-gradient(var(--msui-line-strong), var(--msui-line-strong)) center / 32px 2px no-repeat; }
struct-mocks-root .mk-band-label { position: absolute; z-index: 1; padding: 0 var(--msui-space-2); border-radius: var(--msui-radius-md); background: var(--msui-surface-raised); box-shadow: var(--msui-shadow-float); font-size: var(--msui-text-xs); line-height: var(--msui-leading-sm); white-space: nowrap; }
`;

// ---------------------------------------------------------------------------------------------------------------------
// Fake chains

interface Chain {
  readonly name: string;
  readonly length: number;
  /** The first residue's number. */
  readonly start?: number;
  /** Identical copies collapsed into this block. */
  readonly copies?: number;
  readonly rna?: boolean;
}

const AminoColors = [
  '#8dd3c7',
  '#ffffb3',
  '#bebada',
  '#fb8072',
  '#80b1d3',
  '#fdb462',
  '#b3de69',
  '#fccde5',
  '#d9d9d9',
  '#bc80bd',
  '#ccebc5',
  '#ffed6f',
  '#a6cee3',
  '#1f78b4',
  '#b2df8a',
  '#33a02c',
  '#fb9a99',
  '#e31a1c',
  '#cab2d6',
  '#6a3d9a',
];
const RnaColors = ['#e6ab02', '#a6761d', '#66a61e', '#7570b3'];
const Helix = '#e7298a';
const Strand = '#ffc800';

/** A deterministic sequence of `n` small numbers from a seed. */
function seq(seed: number, n: number, mod: number): number[] {
  const out: number[] = [];
  let x = seed * 9301 + 49297;
  for (let i = 0; i < n; i++) {
    x = (x * 9301 + 49297) % 233280;
    out.push(x % mod);
  }
  return out;
}

/** A chain's residues as boxes (at most 160 drawn: one a bin). */
function Residues(props: { chain: Chain; seed: number; hover?: number }) {
  const n = Math.min(props.chain.length, 160);
  const palette = props.chain.rna ? RnaColors : AminoColors;
  const colors = seq(props.seed, n, palette.length);
  const h = props.hover;
  return (
    <svg class="mk-band-track" viewBox={`0 0 ${n} 12`} preserveAspectRatio="none" aria-hidden="true">
      {colors.map((c, i) => (
        <rect x={i} y="0" width="1" height="12" fill={palette[c]} />
      ))}
      {h !== undefined ? (
        <rect
          x={(h / props.chain.length) * n - 1}
          y="0.5"
          width="3"
          height="11"
          fill="none"
          stroke="var(--msui-text)"
          stroke-width="1"
          vector-effect="non-scaling-stroke"
        />
      ) : null}
    </svg>
  );
}

/** A chain's secondary structure: helices and strands as bars. */
function Secondary(props: { chain: Chain; seed: number }) {
  if (props.chain.rna) return <svg class="mk-band-track" viewBox="0 0 1 12" aria-hidden="true" />;
  const n = 80;
  const runs = seq(props.seed + 7, n, 6);
  const bars: Child[] = [];
  for (let i = 0; i < n; i += 4) {
    const kind = runs[i];
    if (kind < 2) bars.push(<rect x={i} y="2" width="3.4" height="8" rx="0.6" fill={Helix} />);
    else if (kind < 3) bars.push(<rect x={i} y="3" width="2.6" height="6" fill={Strand} />);
  }
  return (
    <svg class="mk-band-track" viewBox={`0 0 ${n} 12`} preserveAspectRatio="none" aria-hidden="true">
      {bars}
    </svg>
  );
}

/** Tick numbers inside a block: a major every so often, minor between (dropped first where narrow). */
function Ticks(props: { chain: Chain }) {
  const { length } = props.chain;
  const start = props.chain.start ?? 1;
  const step = length > 1500 ? 500 : length > 600 ? 200 : length > 250 ? 100 : 50;
  const out: Child[] = [];
  for (let v = Math.ceil(start / step) * step; v < start + length - step / 3; v += step) {
    const at = ((v - start + 1) / length) * 100;
    if (at < 12) continue;
    out.push(
      <span class="mk-band-tick" data-minor={(v / step) % 2 ? '' : undefined} style={`left: ${at}%;`}>
        {String(v)}
      </span>,
    );
  }
  return <>{out}</>;
}

interface BandOptions {
  readonly chains: readonly Chain[];
  readonly join?: 'seamless' | 'border';
  /** Navigation: chains and numbers in one row (proposed) or two (today). */
  readonly nav?: 'one' | 'two';
  readonly rail?: 'shown' | 'hover' | 'zoomed' | 'faint';
  readonly wells?: boolean;
  /** A residue hovered: the chain's index, the residue's number, its label. */
  readonly hover?: { chain: number; residue: number; label: string; at: 'cursor' | 'corner' };
  readonly splitHover?: boolean;
}

function Band(props: BandOptions) {
  const { chains } = props;
  const n = (c: Chain) => `--n: ${c.length};`;
  const row = (cell: (c: Chain, i: number) => Child, well?: boolean) => (
    <div class={well && props.wells ? 'mk-band-row mk-band-well' : 'mk-band-row'}>
      {chains.map((c, i) => (
        <div style={n(c)}>{cell(c, i)}</div>
      ))}
    </div>
  );
  const total = chains.reduce((s, c) => s + c.length, 0);
  const zoomed = props.rail === 'zoomed';
  return (
    <div class="mk-band" data-join={props.join ?? 'seamless'} style="position: relative;">
      {props.nav === 'two' ? (
        <>
          {row((c) => (
            <div class="mk-band-cell">
              <span class="mk-band-chain" data-today="">
                {c.name}
              </span>
            </div>
          ))}
          {row((c) => (
            <div class="mk-band-cell">
              <Ticks chain={c} />
            </div>
          ))}
        </>
      ) : (
        row((c) => (
          <div
            class="mk-band-cell"
            data-tip={c.copies ? `${c.name}: ${c.copies} identical copies, one row for them all` : c.name}
          >
            <span class="mk-band-chain">
              {c.name}
              {c.copies ? <span class="mk-band-more"> ×{c.copies}</span> : null}
            </span>
            <Ticks chain={c} />
          </div>
        ))
      )}
      <div
        class="mk-band-rail"
        data-faint={props.rail === 'faint' ? '' : undefined}
        data-hover={props.rail === 'hover' ? '' : undefined}
        title={
          zoomed
            ? `Residues ${Math.round(total * 0.3)}–${Math.round(total * 0.55)}`
            : 'Every residue: drag an end to zoom'
        }
      >
        <span class="mk-band-thumb" style={zoomed ? 'left: 30%; width: 25%;' : 'left: 5px; right: 5px;'} />
      </div>
      {row(
        (c, i) => (
          <Residues chain={c} seed={i + 1} hover={props.hover?.chain === i ? props.hover.residue : undefined} />
        ),
        true,
      )}
      {row(
        (c, i) => (
          <Secondary chain={c} seed={i + 1} />
        ),
        true,
      )}
      {props.hover?.at === 'cursor' ? (
        <span class="mk-band-label" style={`left: ${hoverLeft(chains, props.hover)}%; top: calc(100% - 4px);`}>
          {props.hover.label}
        </span>
      ) : null}
    </div>
  );
}

/** Where the hovered residue is across the band, as a percent (clamped so the label stays inside). */
function hoverLeft(chains: readonly Chain[], hover: { chain: number; residue: number }) {
  const total = chains.reduce((s, c) => s + c.length, 0);
  const before = chains.slice(0, hover.chain).reduce((s, c) => s + c.length, 0);
  return Math.min(60, ((before + hover.residue) / total) * 100);
}

/** The stage with the band over its top: the canvas's ink, the split's line seamless (a grip shows on hover). */
function BandStage(props: BandOptions & { width?: number; height?: number }) {
  return (
    <Stage width={props.width ?? 720} height={props.height ?? 300}>
      <Band {...props} />
      <div class="mk-band-split" data-hover={props.splitHover ? '' : undefined} title="Drag to resize the band" />
      <div style="flex: 1; display: grid; place-items: center; min-height: 0;">
        <Molecule size={170} />
      </div>
      {props.hover?.at === 'corner' ? (
        <span class="mk-band-label" style="right: var(--msui-space-3); bottom: var(--msui-space-3);">
          {props.hover.label}
        </span>
      ) : null}
    </Stage>
  );
}

const oneChain: Chain[] = [{ name: 'A', length: 486, start: 27 }];

/** A ribosome-like entry: a long RNA, a short one, many proteins. */
const manyChains: Chain[] = [
  { name: '0', length: 2922, rna: true },
  { name: '9', length: 122, rna: true },
  ...'ABCDEFGHIJKLMNOPQRSTUVXYZ'.split('').map((name, i) => ({ name, length: 60 + seq(i + 3, 1, 280)[0] })),
  { name: 'AA', length: 92 },
  { name: 'CA', length: 75 },
];

const bandDecides = [
  'the band joins the canvas seamlessly: the canvas’s ink, no border, no active-panel line, no panel surface; the split stays draggable.',
  'navigation in one row: each chain’s name at its block’s start on the ruler’s line, the residue numbers clear of it; where a block is narrow its numbers go first, then its name (by Seq*’s stride; the name in the tooltip).',
  'the rail is always shown: the window’s segment and its two knobs at every zoom, the fit too; hovering it grows and lights it, dragging an end zooms.',
  'the tracks sit in wells (Seq*’s): a quiet rounded background per track, the canvas’s color under the text at 8 %.',
  'hovering a residue outlines it and shows the canvas’s hover label (residue, number, chain, entry), at the canvas’s bottom end or beside the pointer (kept in the stage, under the band), per the hover label’s setting.',
  'the band scrolls only past its height; a plain vertical wheel over it is the page’s otherwise (Text scrolls its lines inside about the tracks’ height: one scrollbar).',
];

/** Answered at the review (built so): the wells’ tint is text at the theme’s well mix (`@molstar/ui`'s `--msui-surface-well`: light 8 %, dark 14 %); the label beside the pointer under the band. */
const bandQuestions: readonly string[] = [];

export const Band1TQN: Story = {
  name: 'Band, one chain',
  render: () =>
    mocks(() => (
      <>
        <style>{bandStyles}</style>
        <MockPage decides={bandDecides} questions={bandQuestions}>
          {() => (
            <>
              <Place label="Built: seamless, one-row navigation, rail shown, wells">
                <BandStage chains={oneChain} wells />
              </Place>
              <Place label="Built: a residue hovered, the label over the cursor; the split’s grip on hover">
                <BandStage
                  chains={oneChain}
                  wells
                  rail="hover"
                  splitHover
                  hover={{ chain: 0, residue: 263, label: 'SER 290 | A · 1TQN', at: 'cursor' }}
                />
              </Place>
              <Place label="Built: zoomed, the label at the canvas’s corner">
                <BandStage
                  chains={oneChain}
                  wells
                  rail="zoomed"
                  hover={{ chain: 0, residue: 180, label: 'PHE 207 | A · 1TQN', at: 'corner' }}
                />
              </Place>
              <Place label="Today (for compare): the border, the faint rail, no wells">
                <BandStage chains={oneChain} join="border" nav="two" rail="faint" />
              </Place>
            </>
          )}
        </MockPage>
      </>
    )),
};

export const BandManyChains: Story = {
  name: 'Band, many chains',
  render: () =>
    mocks(() => (
      <>
        <style>{bandStyles}</style>
        <MockPage decides={bandDecides} questions={bandQuestions}>
          {() => (
            <>
              <Place label="Built: 29 chains, names and numbers in one row">
                <BandStage chains={manyChains} wells />
              </Place>
              <Place label="Built: narrow (names only where they fit)">
                <BandStage chains={manyChains} wells width={340} />
              </Place>
              <Place label="Today (for compare): two rows">
                <BandStage chains={manyChains} join="border" nav="two" rail="faint" />
              </Place>
            </>
          )}
        </MockPage>
      </>
    )),
};

// ---------------------------------------------------------------------------------------------------------------------
// A large assembly

const sixtyAs: Chain[] = Array.from({ length: 60 }, () => ({ name: 'A', length: 245 }));
const oneOfSixty: Chain[] = [{ name: 'A', length: 245, copies: 60 }];

const assemblyDecides = [
  'identical copies of a chain (one entity, ten units or more) are one block: its name, “×60” after it, one ruler; its hover and selection mark every copy.',
  'hover and selection in the band act on the shown copy only (a residue and a secondary element alike): one instance lit on the canvas, never sixty.',
  'which copy is shown, or every copy as its own block, set in the Sequence node’s inspector (Copies): not built yet, the first copy shown.',
  'chains that differ stay blocks of their own; a structure without copies (fewer than ten) looks as before.',
];

/** Answered at the review (built so): one block per entity for 10 copies or more, every copy below. */
const assemblyQuestions: readonly string[] = [];

function SequenceInspector() {
  const form = new ParamsFormModel({
    copies: PD.Select(
      'one',
      [
        ['one', 'One block per chain'],
        ['all', 'Every copy'],
      ],
      { label: 'Copies' },
    ),
    shown: PD.Select(
      '1',
      Array.from({ length: 60 }, (_, i): [string, string] => [String(i + 1), `Copy ${i + 1} (1_555-${i + 1})`]),
      { label: 'Shown copy' },
    ),
    letters: PD.Boolean(false, { label: 'Letters' }),
  } as PD.Params);
  return (
    <Docked width={280} height={300}>
      <View
        title="Scene"
        view={() => (
          <ViewStack>
            <div>
              <ViewRow icon="sequence" label="Sequence" description="3 tracks · 1 block of 60 copies" />
            </div>
            <ParamsForm form={form} />
          </ViewStack>
        )}
      />
    </Docked>
  );
}

export const LargeAssembly: Story = {
  name: 'Large assembly',
  render: () =>
    mocks(() => (
      <>
        <style>{bandStyles}</style>
        <MockPage decides={assemblyDecides} questions={assemblyQuestions}>
          {() => (
            <>
              <Place label="Built: 60 copies of A as one block, a residue hovered on every copy">
                <BandStage
                  chains={oneOfSixty}
                  wells
                  hover={{ chain: 0, residue: 120, label: 'LYS 120 | A ×60 · 1RB8', at: 'cursor' }}
                />
              </Place>
              <Place label="Proposed, not built yet: the copies in the Sequence node’s inspector">
                <SequenceInspector />
              </Place>
              <Place label="Today (for compare): sixty As">
                <BandStage chains={sixtyAs} join="border" nav="two" rail="faint" />
              </Place>
            </>
          )}
        </MockPage>
      </>
    )),
};
