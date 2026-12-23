/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Inspector pattern (the visual-language design B3, the inspector): identity in the header (the node's name, its kind muted,
// the eye), the facts line, the quick section (only the few custom controls used most: the type strip and the color
// swatches each under a caption naming its value, Uniform's color set in place, the opacity slider), then the full params form (every other param:
// a select per choice with its params button, a group with the quality, a number with its unit), then a section with
// its own action in its well. And the level of a
// volume's representation: the plot, then the level's row (its color tile opens the picker in a popover).

import { derive, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ActionFooter } from '@molstar/ui/components/action-footer/action-footer';
import { Button } from '@molstar/ui/components/button/button';
import { ColorPicker, colorToHex } from '@molstar/ui/components/color/color-picker';
import { Expandable, ExpandableList } from '@molstar/ui/components/expandable/expandable';
import { sigmaOf, type LevelUnit, levelText } from '@molstar/struct-viewer/parts/iso-level/units';
import { Icon } from '@molstar/ui/components/icon/icon';
import { IsoLevelControl } from '@molstar/struct-viewer/parts/iso-level/iso-level';
import { ParamsForm } from '@molstar/ui/forms/params/params-form';
import { Popover } from '@molstar/ui/components/popover/popover';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { ColorTile, Swatches } from '@molstar/ui/components/swatches/swatches';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { type Child, Show } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { ViewRow } from '@molstar/ui/components/view/row';
import { ViewStack } from '@molstar/ui/components/view/blocks';
import { AllThemes, AllTypes, density, ReprTypes, Themes } from './data.js';

/** A block with no label of its own (a strip under its caption) on the text column: `.msui-block` (styles §8.2). */
export function Block(props: { children: Child }) {
  return (
    <div class="msui-block" style="display: grid;">
      {props.children}
    </div>
  );
}

/** The header's eye (a view's action: a ghost sm icon button, styles §8.4). */
export function HeaderEye(props: { name: string; hidden: State<boolean> }) {
  return (
    <Button
      variant="ghost"
      size="sm"
      title={`Visibility of ${props.name}`}
      pressed={derive(props.hidden, (h) => !h)}
      data-eye=""
      onClick={() => props.hidden.set(!props.hidden.value)}
      icon={
        <Show when={props.hidden} fallback={() => <Icon name="eye" />}>
          {() => <Icon name="eye-off" />}
        </Show>
      }
    />
  );
}

const group = (params: PD.Params, label?: string) => PD.Group(params, label ? { label } : undefined);

/** A choice's params, per choice (the mapped param: its select, its params button opening them in place). */
const typeCases: Record<string, PD.Params> = {
  cartoon: {
    sizeFactor: PD.Numeric(0.2, { min: 0.05, max: 1, step: 0.05 }, { label: 'Size factor' }),
    tubularHelices: PD.Boolean(false, { label: 'Tubular helices' }),
  },
  'ball-and-stick': {
    sizeFactor: PD.Numeric(0.15, { min: 0.05, max: 1, step: 0.05 }, { label: 'Size factor' }),
    aromaticBonds: PD.Boolean(true, { label: 'Aromatic bonds' }),
  },
  spacefill: { sizeFactor: PD.Numeric(1, { min: 0.1, max: 2, step: 0.05 }, { label: 'Size factor' }) },
  surface: { probeRadius: PD.Numeric(1.4, { min: 0, max: 3, step: 0.1 }, { label: 'Probe radius' }) },
  putty: { sizeFactor: PD.Numeric(0.2, { min: 0.05, max: 1, step: 0.05 }, { label: 'Size factor' }) },
};

const mapped = (list: [string, string][], cases: (key: string) => PD.Params, label: string, first: string) =>
  PD.MappedStatic(first, Object.fromEntries(list.map(([k]) => [k, group(cases(k))])), { label, options: list });

/** The full form (B3): a select per choice with its params button, then a group and a number with its unit. */
const fullParams = {
  type: mapped(AllTypes, (k) => typeCases[k] ?? {}, 'Type', 'cartoon'),
  colorTheme: mapped(
    AllThemes,
    (k): PD.Params =>
      k === 'uniform'
        ? { value: PD.Color(0x9aa3ad as never) }
        : {
            palette: PD.Select('default', [
              ['default', 'Default'],
              ['colorblind', 'Colorblind safe'],
            ] as [string, string][]),
          },
    'Color theme',
    'chain-id',
  ),
  sizeTheme: mapped(
    [
      ['uniform', 'Uniform'],
      ['physical', 'Physical'],
    ],
    (k): PD.Params =>
      k === 'uniform' ? { value: PD.Numeric(1, { min: 0.1, max: 4, step: 0.1 }) } : { scale: PD.Numeric(1) },
    'Size theme',
    'uniform',
  ),
  visuals: PD.Group(
    {
      quality: PD.Select('auto', [
        ['auto', 'Auto'],
        ['high', 'High'],
        ['medium', 'Medium'],
        ['low', 'Low'],
      ] as [string, string][]),
      doubleSided: PD.Boolean(false, { label: 'Double sided' }),
      flatShaded: PD.Boolean(false, { label: 'Flat shaded' }),
    },
    { label: 'Visuals' },
  ),
  radiusOffset: PD.Numeric(0, { min: 0, max: 4, step: 0.1 }, { label: 'Radius offset' }),
};

const fullUnits = { radiusOffset: 'Å' };

/** A section's own params (its action applies them: `ActionFooter` in its well). */
const clipParams = {
  shape: PD.Select('sphere', [
    ['sphere', 'Sphere'],
    ['plane', 'Plane'],
    ['box', 'Box'],
  ] as [string, string][]),
  invert: PD.Boolean(false),
  radius: PD.Numeric(12, { min: 1, max: 60, step: 1 }),
};

/** "N changed" (B3: what changed, not what did not), or nothing. */
const changed = (form: ParamsFormModel<PD.Params>) =>
  derive(form.values, (v) => {
    const n = Object.keys(form.params).filter(
      (k) => !PD.isParamEqual(form.params[k], v[k], PD.getDefaultValues(form.params)[k]),
    ).length;
    return n ? `${n} changed` : '';
  });

/** A representation's inspector body (B3): facts, the quick section, the full form, a section with its action. */
export function ReprInspector(props: {
  narrow?: boolean;
  clipOpen?: boolean;
  /** The docked place the Uniform color's picker covers (styles §6). */
  column?: () => HTMLElement | undefined;
}) {
  const type = new State('cartoon');
  const theme = new State('chain-id');
  const quick = new ParamsFormModel({ opacity: PD.Numeric(100, { min: 0, max: 100, step: 1 }) });
  const full = new ParamsFormModel(fullParams, undefined, {
    onChange: (v, name) => {
      if (name === 'type') type.set(String(v.type.name));
      if (name === 'colorTheme') theme.set(String(v.colorTheme.name));
    },
  });
  const pickType = (t: string) =>
    full.set('type', { name: t, params: PD.getDefaultValues(typeCases[t] ?? {}) } as never);
  const pickTheme = (t: string) =>
    full.set('colorTheme', { name: t, params: fullParams.colorTheme.map(t).defaultValue } as never);
  // The Uniform tile's color, set in place (styles §6): the uniform theme's param in the full form.
  const uniform = derive(full.values, (v) =>
    v.colorTheme.name === 'uniform' ? Number((v.colorTheme.params as { value: number }).value) : 0x9aa3ad,
  );
  const pickUniform = (c: number) => full.set('colorTheme', { name: 'uniform', params: { value: c } } as never);
  const clip = new ParamsFormModel(clipParams, { shape: 'sphere', invert: true, radius: 18 });
  const typeName = (t: string) => AllTypes.find(([k]) => k === t)?.[1] ?? t;
  const themeName = (t: string) => AllThemes.find(([k]) => k === t)?.[1] ?? t;
  return (
    <ViewStack>
      <ViewRow plain label="Chain A" description="1CBS · 137 residues · 1,091 atoms" />
      <Block>
        <Segmented
          label="Type"
          valueLabel={derive(type, typeName)}
          options={ReprTypes.map((t) => ({ value: t.value, label: t.label, icon: t.icon }))}
          value={derive(type, (t) => t)}
          iconOnly
          size={props.narrow ? 'md' : 'lg'}
          onChange={pickType}
        />
      </Block>
      <Block>
        <Swatches
          label="Color"
          valueLabel={derive(theme, themeName)}
          options={Themes}
          value={derive(theme, (t) => t)}
          onChange={pickTheme}
          color={{ value: uniform, onChange: pickUniform, column: props.column }}
        />
      </Block>
      <ParamsForm form={quick} units={{ opacity: '%' }} />
      <ParamsForm form={full} units={fullUnits} />
      <ExpandableList>
        <Expandable
          title="Clipping"
          open={!!props.clipOpen}
          trailing={changed(clip as never)}
          footer={() => <ActionFooter action={{ label: 'Apply', run: () => {} }} onReset={() => clip.reset()} />}
        >
          {() => <ParamsForm form={clip} units={{ radius: 'Å' }} />}
        </Expandable>
      </ExpandableList>
    </ViewStack>
  );
}

/** The level's row: its color tile (a press opens the picker in a popover), its name, the other unit, the value. */
function LevelRow(props: {
  value: State<number>;
  color: State<number>;
  unit: State<LevelUnit>;
  column?: () => HTMLElement | undefined;
  open?: boolean;
}) {
  const { value, color, unit } = props;
  const { stats } = density();
  const anchor = new State<HTMLElement | undefined>(undefined);
  const shown = derive([value, unit], (v, u) => (u === 'sigma' ? sigmaOf(v, stats).toFixed(2) : v.toPrecision(3)));
  const tile = (
    <ColorTile
      colors={derive(color, (c) => [colorToHex(c)])}
      label="Isosurface color"
      expanded={derive(anchor, (a) => !!a)}
      onClick={(e) => anchor.set(anchor.value ? undefined : (e.currentTarget as HTMLElement))}
    />
  ) as HTMLElement;
  if (props.open) setTimeout(() => anchor.set(tile), 50);
  return (
    <>
      <ViewRow
        icon={tile}
        label="Isosurface"
        description={derive([value, unit], (v, u) => levelText(u === 'sigma' ? 'absolute' : 'sigma', v, stats))}
        trailing={
          <>
            <span style="display: grid; width: calc(14 * var(--msui-unit));">
              <TextInput size="sm" value={shown} aria-label="Iso value" />
            </span>
            <span class="msui-label">{derive(unit, (u) => (u === 'sigma' ? 'σ' : ''))}</span>
          </>
        }
      />
      <Show when={anchor}>
        {(a) => (
          <Popover
            anchor={a}
            align="start"
            column={props.column?.() ?? null}
            title="Isosurface color"
            onClose={() => anchor.set(undefined)}
          >
            <Block>
              <ColorPicker value={color} onChange={(c) => color.set(c)} />
            </Block>
          </Popover>
        )}
      </Show>
    </>
  );
}

/** A volume representation's inspector body: the levels' plot, the level's row, the rest of its params. */
export function LevelInspector(props: { column?: () => HTMLElement | undefined; pickerOpen?: boolean }) {
  const { stats, histogram } = density();
  const value = new State(stats.mean + 1.5 * stats.sigma);
  const color = new State(0x3362b2);
  const unit = new State<LevelUnit>('sigma');
  const rest = new ParamsFormModel({
    opacity: PD.Numeric(100, { min: 0, max: 100, step: 1 }),
    visuals: PD.Group(
      { wireframe: PD.Boolean(false), flatShaded: PD.Boolean(false, { label: 'Flat shaded' }) },
      { label: 'Visuals' },
    ),
  });
  return (
    <ViewStack>
      <ViewRow plain label="EMD-1832" description="2Fo-Fc · 96 × 96 × 96 · 1.2 Å" />
      <IsoLevelControl
        stats={stats}
        histogram={histogram}
        unit={unit}
        levels={derive([value, color], (v, c) => [{ id: 'iso', label: 'Isosurface', value: v, color: c }])}
        onChange={(_id, v) => value.set(v)}
      />
      <LevelRow value={value} color={color} unit={unit} column={props.column} open={props.pickerOpen} />
      <ParamsForm form={rest} units={{ opacity: '%' }} />
    </ViewStack>
  );
}
