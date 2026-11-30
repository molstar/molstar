/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Mock: the command menu's form. Each chip names its param (the name muted, the value after it); the few a person sets
// (Download structure: source, ID) inline as chips, every other param under Options (a concise fold saying what
// changed); the results list a short description per command (the Download commands told apart).

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Button } from '@molstar/ui/components/button/button';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { installTooltips } from '@molstar/ui/components/tooltip/tooltip';
import { type Child, onCleanup } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { ViewRow } from '@molstar/ui/shell/view-frame';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { ConciseFold, MockPage, mocks, Place } from './support.js';

const meta: Meta = { title: 'Viewer/Design/Mocks/Command form', parameters: { layout: 'fullscreen' } };
export default meta;
type Story = StoryObj;

/** The menu's own looks (proposed: the command menu's chips with their names), tokens only. */
const menuStyles = `
struct-mocks-root .mk-cmd { display: grid; width: 560px; max-width: 100%; min-width: 0; border-radius: var(--msui-radius-lg); background: var(--msui-surface); color: var(--msui-text); box-shadow: var(--msui-shadow-float); overflow: hidden; }
struct-mocks-root .mk-cmd-part { display: grid; gap: var(--msui-space-2); padding: var(--msui-space-3); min-width: 0; }
struct-mocks-root .mk-cmd-part + .mk-cmd-part { border-top: 1px solid var(--msui-line); }
struct-mocks-root .mk-cmd-head { display: flex; flex-wrap: wrap; align-items: center; gap: var(--msui-space-2); min-width: 0; }
struct-mocks-root .mk-cmd-title { font-weight: var(--msui-weight-strong); white-space: nowrap; }
struct-mocks-root .mk-chip { display: inline-flex; align-items: center; gap: var(--msui-space-1); max-width: 100%; min-width: 0; height: var(--msui-row); padding-inline: var(--msui-space-2); border-radius: var(--msui-radius-md); background: var(--msui-control); box-shadow: inset 0 0 0 1px var(--msui-field-edge); --msui-icon-size: var(--msui-icon-sm); }
struct-mocks-root button.mk-chip:hover { background: var(--msui-control-hover); }
struct-mocks-root .mk-chip-name { color: var(--msui-text-muted); white-space: nowrap; }
struct-mocks-root .mk-chip-value { white-space: nowrap; overflow: hidden; text-overflow: ellipsis; min-width: 0; }
struct-mocks-root .mk-chip input { width: 8ch; }
struct-mocks-root .mk-cmd-run { margin-inline-start: auto; }
struct-mocks-root .mk-keys { display: flex; flex-wrap: wrap; gap: var(--msui-space-1) var(--msui-space-3); color: var(--msui-text-muted); font-size: var(--msui-text-xs); line-height: var(--msui-leading-xs); }
struct-mocks-root .mk-key { display: inline-block; min-width: 2ch; margin-inline-end: var(--msui-space-1); padding-inline: var(--msui-space-1); border-radius: var(--msui-radius-sm); box-shadow: inset 0 0 0 1px var(--msui-line-strong); text-align: center; }
struct-mocks-root .mk-cmd-list { padding-block: var(--msui-space-1); }
`;

const decides = [
  'every chip names its param: the name muted, then the value (“Source PDB”, “ID 1tqn”, “Format bcif”); a bare value never stands alone.',
  'a command declares the few params a person sets (Download structure: source and ID; Download density: source, ID, type): those are the chips inline; every other param is under Options.',
  'Options is the concise fold (a label, a chevron, “2 changed” muted); unfolded it is the regular params form, at its defaults unless changed.',
  'Run is the one accent, at the head’s end; greyed with why while a required chip is empty (“Type an ID”).',
  'a result names the command and says in a few words what it does (“A model by its ID from PDB, AlphaFold DB, …”): the Download commands told apart at a glance; its area after it, muted.',
];

const questions = [
  'a command’s inline params: a `primary` list on the command (the mock) or the params’ own flag (`PD.*({ isPrimary })`)?',
  'the descriptions: a `description` on every command (shown in the list and Help), or only where the names collide?',
];

function Keys() {
  const key = (k: string, what: string) => (
    <span>
      <span class="mk-key">{k}</span>
      {what}
    </span>
  );
  return (
    <div class="mk-keys">
      {key('↑↓', 'choose')}
      {key('tab', 'next field')}
      {key('↵', 'run')}
      {key('esc', 'commands')}
    </div>
  );
}

/** A chip of a choice: its name, its value, a chevron (it opens the choices). */
function ChoiceChip(props: { name: string; value: string }) {
  return (
    <button type="button" class="mk-chip" aria-haspopup="listbox" data-tip={`${props.name}: ${props.value}`}>
      <span class="mk-chip-name">{props.name}</span>
      <span class="mk-chip-value">{props.value}</span>
      <Icon name="chevron-down" />
    </button>
  );
}

/** A chip of a text: its name, then the field. */
function TextChip(props: { name: string; value: string; placeholder?: string }) {
  return (
    <span class="mk-chip">
      <span class="mk-chip-name">{props.name}</span>
      <TextInput size="sm" value={props.value} placeholder={props.placeholder} aria-label={props.name} />
    </span>
  );
}

function CommandMenu(props: { children: Child }) {
  return (
    <div class="mk-cmd" ref={(el: HTMLElement) => onCleanup(installTooltips(el))} role="dialog" aria-label="Commands">
      {props.children}
    </div>
  );
}

const structureExtras = {
  mirror: PD.Select(
    'rcsb',
    [
      ['rcsb', 'RCSB PDB'],
      ['pdbe', 'PDBe'],
      ['pdbj', 'PDBj'],
    ],
    { label: 'Mirror' },
  ),
  format: PD.Select(
    'bcif',
    [
      ['cif', 'cif'],
      ['bcif', 'bcif'],
    ],
    { label: 'Format' },
  ),
  label: PD.Text('', { label: 'Label' }),
  preset: PD.Select(
    'auto',
    [
      ['auto', 'Automatic'],
      ['cartoon', 'Cartoon'],
    ],
    { label: 'Representation' },
  ),
  assembly: PD.Select(
    'default',
    [
      ['default', 'Default'],
      ['model', 'Model'],
      ['1', 'Assembly 1'],
    ],
    { label: 'Assembly' },
  ),
  frames: PD.Boolean(false, { label: 'Every model as a frame' }),
};

const densityExtras = {
  detail: PD.Select(
    'auto',
    [
      ['auto', 'Automatic'],
      ['low', 'Low'],
      ['high', 'High'],
    ],
    { label: 'Detail' },
  ),
  streaming: PD.Boolean(true, { label: 'Stream around the view' }),
};

function DownloadStructure(props: { id: string; options?: boolean; changed?: Record<string, unknown> }) {
  const empty = !props.id;
  const form = new ParamsFormModel(structureExtras as PD.Params, props.changed as never);
  const changed = Object.keys(props.changed ?? {}).length;
  return (
    <CommandMenu>
      <div class="mk-cmd-part">
        <div class="mk-cmd-head">
          <span class="mk-cmd-title">Download structure</span>
          <ChoiceChip name="Source" value="PDB" />
          <TextChip name="ID" value={props.id} placeholder="1tqn" />
          <span class="mk-cmd-run">
            <Button
              variant="primary"
              size="sm"
              icon="download"
              disabled={empty}
              title={empty ? 'Type an ID' : 'Run (↵)'}
            >
              Run
            </Button>
          </span>
        </div>
      </div>
      <div class="mk-cmd-part">
        <ConciseFold
          title="Options"
          meta={changed ? `${changed} changed` : undefined}
          open={props.options}
          block={false}
        >
          {() => <ParamsForm form={form} />}
        </ConciseFold>
      </div>
      <div class="mk-cmd-part">
        <Keys />
      </div>
    </CommandMenu>
  );
}

function DownloadDensity() {
  const form = new ParamsFormModel(densityExtras as PD.Params);
  return (
    <CommandMenu>
      <div class="mk-cmd-part">
        <div class="mk-cmd-head">
          <span class="mk-cmd-title">Download density</span>
          <ChoiceChip name="Source" value="PDBe (X-ray)" />
          <TextChip name="ID" value="1tqn" />
          <ChoiceChip name="Type" value="2Fo-Fc and Fo-Fc" />
          <span class="mk-cmd-run">
            <Button variant="primary" size="sm" icon="download">
              Run
            </Button>
          </span>
        </div>
      </div>
      <div class="mk-cmd-part">
        <ConciseFold title="Options" block={false}>
          {() => <ParamsForm form={form} />}
        </ConciseFold>
      </div>
      <div class="mk-cmd-part">
        <Keys />
      </div>
    </CommandMenu>
  );
}

const results: { icon: IconName; title: string; what: string; area: string; picked?: boolean }[] = [
  {
    icon: 'structure',
    title: 'Download structure',
    what: 'A model by its ID: PDB, AlphaFold DB, …',
    area: 'Data',
    picked: true,
  },
  { icon: 'volume', title: 'Download density', what: 'The maps of a loaded entry', area: 'Data' },
  { icon: 'file', title: 'Download file', what: 'Any file by its URL', area: 'Data' },
  { icon: 'download', title: 'Download', what: 'A structure, map or session by URL or ID', area: 'Data' },
  { icon: 'image', title: 'Export', what: 'An image, an animation or the session', area: 'View' },
];

function Results(props: { query: string }) {
  return (
    <CommandMenu>
      <div class="mk-cmd-part">
        <TextInput search value={props.query} aria-label="Search commands" />
      </div>
      <div class="mk-cmd-part mk-cmd-list" role="listbox" aria-label="Commands">
        <div class="msui-list">
          {results.map((r) => (
            <ViewRow
              role="option"
              aria-selected={r.picked ? 'true' : 'false'}
              icon={r.icon}
              label={r.title}
              description={r.what}
              trailing={<span style="color: var(--msui-text-subtle);">{r.area}</span>}
            />
          ))}
        </div>
      </div>
      <div class="mk-cmd-part">
        <Keys />
      </div>
    </CommandMenu>
  );
}

const page = (content: () => Child) =>
  mocks(() => (
    <>
      <style>{menuStyles}</style>
      <MockPage decides={decides} questions={questions}>
        {content}
      </MockPage>
    </>
  ));

export const Form: Story = {
  render: () =>
    page(() => (
      <>
        <Place label="Proposed: Download structure, the defaults inline">
          <DownloadStructure id="1tqn" />
        </Place>
        <Place label="Proposed: Options open, 2 changed">
          <DownloadStructure id="1tqn" options changed={{ format: 'cif', assembly: '1' }} />
        </Place>
        <Place label="Proposed: empty ID (Run says why)">
          <DownloadStructure id="" />
        </Place>
        <Place label="Proposed: Download density, its own few inline">
          <DownloadDensity />
        </Place>
      </>
    )),
};

export const ResultsList: Story = {
  name: 'Results',
  render: () =>
    page(() => (
      <Place label="Proposed: the Download commands, each with what it does">
        <Results query="download" />
      </Place>
    )),
};
