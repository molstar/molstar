/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Mock: the toast's timer band and the inspector header's reset. A toast that closes by itself drains a thin band at
// its foot to its close, held while hovered or focused (the timer with it), still under reduced motion; its action
// (Restore, Undo) a button. The inspector's header gets a reset beside the eye, shown only while a param differs from
// its default.

import { derive, State } from '@molstar/core/reactive';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Button } from '@molstar/ui/components/button/button';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { type Child, For, onCleanup, Show } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { ViewRow, ViewStack } from '@molstar/ui/shell/view-frame';
import { StatusPill } from '@molstar/ui/status/status-line';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Docked, MockPage, Molecule, mocks, Place, Stage, View } from './support.js';

const meta: Meta = { title: 'Viewer/Design/Mocks/Toast and reset', parameters: { layout: 'fullscreen' } };
export default meta;
type Story = StoryObj;

// ---------------------------------------------------------------------------------------------------------------------
// The toast

const toastDecides = [
  'every toast that closes by itself shows a thin band at its foot draining to its close (start to end, mirrored right to left); an error that stays has none.',
  'hovering or focusing the toast holds the band and the timer together; leaving starts both from where they were.',
  'under reduced motion the band stays still (full) and the toast still closes on time: the timer is not motion.',
  'its action is a Button (an icon and the verb: Restore, Undo), never text after a dot; the ✕ last.',
  'the band replaces today’s ring around the ✕: one sign, under the whole toast, read at a glance.',
  'a toast closes after 5 s by default (the author, 2026-11-30: 8 s too long), a setting (Settings › Toasts close after, 2–15 s; the story’s Seconds control); an error ignores it and stays until closed.',
];

const toastQuestions = [
  'the band’s ink: text-subtle (the mock) or the kind’s color (success, info)?',
  'the band as StatusPill’s `autoDismiss` look in @molstar/ui (replacing the ring), or an option beside it?',
];

interface ToastSpec {
  readonly icon: IconName;
  readonly text: string;
  readonly action?: { label: string; icon: IconName };
  /** Closes by itself (any value: the page sets it from the setting); none: it stays (an error). */
  readonly ms?: number;
  readonly kind?: 'error';
  /** Drawn held (as hovered: the band and the timer stopped). */
  readonly held?: boolean;
  /** Drawn as under reduced motion: the band still. */
  readonly still?: boolean;
}

/** A toast (proposed: StatusPill's timer band): icon, text, its action as a button, ✕; the band at its foot. */
function Toast(props: { spec: ToastSpec; onDismiss(): void }) {
  const t = props.spec;
  let left = t.ms ?? 0;
  let since = 0;
  let timer: ReturnType<typeof setTimeout> | undefined;
  let held = !!t.held;
  const run = () => {
    if (timer) clearTimeout(timer);
    timer = undefined;
    if (held || !t.ms) return;
    since = performance.now();
    timer = setTimeout(() => props.onDismiss(), left);
  };
  const hold = (on: boolean) => {
    if (t.held || on === held) return;
    held = on;
    if (on) {
      if (timer) left -= performance.now() - since;
      if (timer) clearTimeout(timer);
      timer = undefined;
    } else run();
  };
  run();
  onCleanup(() => timer && clearTimeout(timer));
  return (
    <div
      class="mk-toast"
      role={t.kind === 'error' ? 'alert' : 'status'}
      data-mk-held={t.held ? '' : undefined}
      data-mk-still={t.still ? '' : undefined}
      onPointerEnter={() => hold(true)}
      onPointerLeave={() => hold(false)}
      onFocusIn={() => hold(true)}
      onFocusOut={(e: FocusEvent) => {
        if (!(e.currentTarget as Element).contains(e.relatedTarget as Node | null)) hold(false);
      }}
    >
      <span class="mk-toast-icon">
        <Icon name={t.icon} />
      </span>
      <span class="mk-toast-text" data-tip-overflow="">
        {t.text}
      </span>
      {t.action ? (
        <Button size="sm" icon={t.action.icon}>
          {t.action.label}
        </Button>
      ) : null}
      <Button variant="ghost" size="sm" icon="x" title="Dismiss" onClick={() => props.onDismiss()} />
      {t.ms ? <span class="mk-toast-band" style={`--mk-ms: ${t.ms}ms;`} aria-hidden="true" /> : null}
    </div>
  );
}

/** A stage with its toasts at the foot, a Show again to replay them. */
function ToastStage(props: { toasts: readonly ToastSpec[]; seconds: State<number>; width?: number }) {
  const shown = new State<readonly { id: number; spec: ToastSpec }[]>([]);
  let n = 0;
  // a toast that closes by itself takes the setting's time; an error (no `ms`) stays
  const replay = () =>
    shown.set(
      props.toasts.map((spec) => ({ id: n++, spec: spec.ms ? { ...spec, ms: props.seconds.value * 1000 } : spec })),
    );
  const sub = props.seconds.subscribe(replay);
  onCleanup(() => sub.unsubscribe());
  return (
    <div style="display: grid; grid-template-columns: minmax(0, 1fr); gap: var(--msui-space-2); justify-items: start; min-width: 0; max-width: 100%;">
      <Stage width={props.width ?? 420} height={240}>
        <div style="flex: 1; display: grid; place-items: center;">
          <Molecule size={160} />
        </div>
        <div style="position: absolute; inset-inline: var(--msui-space-3); bottom: var(--msui-space-3); display: grid; gap: var(--msui-space-2); justify-items: center;">
          <For each={shown}>
            {(item) => (
              <Toast spec={item.spec} onDismiss={() => shown.set(shown.value.filter((x) => x.id !== item.id))} />
            )}
          </For>
        </div>
      </Stage>
      <Button size="sm" icon="rotate-ccw" onClick={replay}>
        Show again
      </Button>
    </div>
  );
}

const restore: ToastSpec = {
  icon: 'mouse-pointer-click',
  text: 'Selection cleared',
  action: { label: 'Restore', icon: 'undo-2' },
  ms: 1,
};

/** The setting the toasts read (Settings › Toasts close after), in seconds. */
function ToastSetting(props: { seconds: State<number> }) {
  const form = new ParamsFormModel({
    toastSeconds: PD.Numeric(props.seconds.value, { min: 2, max: 15, step: 1 }, { label: 'Toasts close after' }),
  } as PD.Params);
  const sub = form.values.subscribe((v) => props.seconds.set(v.toastSeconds as number));
  onCleanup(() => sub.unsubscribe());
  return (
    <Docked width={280} height={120}>
      <View title="Settings" view={() => <ParamsForm form={form} units={{ toastSeconds: 's' }} />} />
    </Docked>
  );
}

export const Toasts: StoryObj<{ seconds: number }> = {
  args: { seconds: 5 },
  argTypes: { seconds: { name: 'Seconds', control: { type: 'range', min: 2, max: 15, step: 1 } } },
  render: (args) =>
    mocks(() => {
      // the setting, shared by every place on the page (each theme its own)
      const settings = new Map<string, State<number>>();
      const seconds = (theme: string) => {
        let s = settings.get(theme);
        if (!s) settings.set(theme, (s = new State(args.seconds ?? 5)));
        return s;
      };
      return (
        <MockPage decides={toastDecides} questions={toastQuestions}>
          {(column) => (
            <>
              <Place label="Proposed: the setting (5 s by default)">
                <ToastSetting seconds={seconds(column.theme)} />
              </Place>
              <Place label="Proposed: running (hover to hold it)">
                <ToastStage seconds={seconds(column.theme)} toasts={[restore]} />
              </Place>
              <Place label="Proposed: held while hovered or focused">
                <ToastStage seconds={seconds(column.theme)} toasts={[{ ...restore, held: true }]} />
              </Place>
              <Place label="Proposed: reduced motion (the band still)">
                <ToastStage seconds={seconds(column.theme)} toasts={[{ ...restore, still: true }]} />
              </Place>
              <Place label="Proposed: two at once, long text">
                <ToastStage
                  seconds={seconds(column.theme)}
                  toasts={[
                    { icon: 'move-3d', text: 'Placed ‘1TQN’', action: { label: 'Undo', icon: 'undo-2' }, ms: 1 },
                    {
                      icon: 'eye-off',
                      text: 'Hidden: 1 residue (ASP 301 · A · 1TQN), transparency 100 %',
                      action: { label: 'Undo', icon: 'undo-2' },
                      ms: 1,
                    },
                  ]}
                />
              </Place>
              <Place label="Proposed: an error stays (no band)">
                <ToastStage
                  seconds={seconds(column.theme)}
                  toasts={[
                    {
                      icon: 'circle-alert',
                      text: 'No entry 9XYZ in PDB',
                      action: { label: 'Retry', icon: 'refresh-cw' },
                      kind: 'error',
                    },
                  ]}
                />
              </Place>
              <Place label="Today (for compare: the ring around ✕)">
                <Stage width={420} height={120}>
                  <div style="position: absolute; inset-inline: var(--msui-space-3); bottom: var(--msui-space-3); display: grid; justify-items: center;">
                    <StatusPill
                      icon={<Icon name="undo-2" />}
                      text="Selection cleared · Restore"
                      onClick={() => {}}
                      onDismiss={() => {}}
                      autoDismiss={600000}
                    />
                  </div>
                </Stage>
              </Place>
            </>
          )}
        </MockPage>
      );
    }),
};

// ---------------------------------------------------------------------------------------------------------------------
// The inspector header's reset

const resetDecides = [
  'every inspector’s header is one row: the node’s icon, its name, its kind muted, then on the trailing column the reset and the eye.',
  'the reset (rotate-ccw, “Reset to defaults · 2 changed” in its tooltip) shows only while a param differs from its default; it sits before the eye, so the eye never moves when it comes and goes.',
  'one press resets every param of the inspector (one History step, Undo takes it back); a param’s own Use default stays in the form.',
  'the same header in every inspector: a representation, a volume’s level, Canvas settings’ groups.',
];

const resetQuestions = ['the reset’s icon: rotate-ccw (the mock) or list-restart?'];

const reprParams = {
  type: PD.Select(
    'cartoon',
    [
      ['cartoon', 'Cartoon'],
      ['ball-and-stick', 'Ball & stick'],
      ['spacefill', 'Spacefill'],
      ['gaussian-surface', 'Gaussian surface'],
      ['molecular-surface', 'Molecular surface'],
    ],
    { label: 'Type' },
  ),
  color: PD.Select(
    'chain-id',
    [
      ['chain-id', 'Chain ID'],
      ['element-symbol', 'Element symbol'],
      ['secondary-structure', 'Secondary structure'],
    ],
    { label: 'Color theme' },
  ),
  opacity: PD.Numeric(100, { min: 0, max: 100, step: 1 }),
  size: PD.Numeric(1, { min: 0.1, max: 3, step: 0.05 }),
};

const levelParams = {
  level: PD.Numeric(1.5, { min: -5, max: 5, step: 0.1 }),
  color: PD.Color(Color(0x3362b2)),
  opacity: PD.Numeric(30, { min: 0, max: 100, step: 1 }),
  wireframe: PD.Boolean(false),
};

const units = { opacity: '%', size: '×', level: 'σ' };

/** How many params differ from their defaults. */
function changedCount(form: ParamsFormModel<PD.Params>) {
  const defaults = PD.getDefaultValues(form.params);
  return derive(
    form.values,
    (v) => Object.keys(form.params).filter((k) => !PD.isParamEqual(form.params[k], v[k], defaults[k])).length,
  );
}

/** An inspector: its header row (icon, name, kind, the reset while something differs, the eye), then its form. */
function Inspector(props: { icon: IconName; name: string; kind: string; form: ParamsFormModel<PD.Params> }) {
  const { form } = props;
  const changed = changedCount(form);
  return (
    <ViewStack>
      <div class="msui-list">
        <ViewRow
          icon={props.icon}
          label={props.name}
          description={props.kind}
          trailing={
            <>
              <Show when={derive(changed, (n) => (n ? n : undefined))}>
                {(n) => (
                  <Button
                    variant="ghost"
                    size="xs"
                    icon="rotate-ccw"
                    title={`Reset to defaults · ${n} changed`}
                    rowState
                    onClick={() => form.reset()}
                  />
                )}
              </Show>
              <Button variant="ghost" size="xs" icon="eye" title="Hide" rowState />
            </>
          }
        />
      </div>
      <ParamsForm form={form} units={units} />
    </ViewStack>
  );
}

const inspector = (width: number, body: () => Child) => (
  <Docked width={width} height={260}>
    <View title="Scene" view={body} />
  </Docked>
);

export const InspectorReset: Story = {
  name: 'Inspector reset',
  render: () =>
    mocks(() => (
      <MockPage decides={resetDecides} questions={resetQuestions}>
        {() => (
          <>
            <Place label="Proposed: a representation, 2 changed (reset shown)">
              {inspector(280, () => (
                <Inspector
                  icon="cartoon"
                  name="Polymer"
                  kind="Representation"
                  form={new ParamsFormModel(reprParams as PD.Params, { type: 'spacefill', opacity: 60 })}
                />
              ))}
            </Place>
            <Place label="Proposed: at its defaults (no reset; change one)">
              {inspector(280, () => (
                <Inspector
                  icon="volume"
                  name="2Fo-Fc"
                  kind="Volume level"
                  form={new ParamsFormModel(levelParams as PD.Params)}
                />
              ))}
            </Place>
            <Place label="Proposed: long name, narrowest (180)">
              {inspector(180, () => (
                <Inspector
                  icon="cartoon"
                  name="Cytochrome P450 3A4 polymer"
                  kind="Representation"
                  form={new ParamsFormModel(reprParams as PD.Params, { size: 1.5 })}
                />
              ))}
            </Place>
          </>
        )}
      </MockPage>
    )),
};
