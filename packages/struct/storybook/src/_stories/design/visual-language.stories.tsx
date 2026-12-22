/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The live examples of the Visual language page (`<Canvas of>`): each rule's Do and Don't side by side at a panel's
// width, then the worked examples. Not listed in the sidebar (`!dev`): the page shows them. A Do is built only from
// `@molstar/ui`'s components and tokens on fake data, except the drawings of proposed additions (support.tsx), each
// captioned; a Don't may hand-style, and says so. Light and dark by the toolbar's theme.
//
// Stays whole (past 800 lines): one story file is one Storybook title, whose ids `visual-language.mdx`'s `<Canvas of>` and
// the layout gate name; the stories share its fake data and helpers, so a split changes the ids for no gain.

import { derive, State } from '@molstar/core/reactive';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ActionFooter } from '@molstar/ui/components/action-footer/action-footer';
import { Button } from '@molstar/ui/components/button/button';
import { Expandable } from '@molstar/ui/components/expandable/expandable';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { Segmented, type SegmentedOption } from '@molstar/ui/components/segmented/segmented';
import { Swatches } from '@molstar/ui/components/swatches/swatches';
import {
  Toolbar,
  type ToolbarFace,
  type ToolbarGroup,
  type ToolbarMenuRow,
} from '@molstar/ui/components/toolbar/toolbar';
import { installTooltips } from '@molstar/ui/components/tooltip/tooltip';
import { Loading, SkeletonRows } from '@molstar/ui/components/skeleton/skeleton';
import { type Child, onCleanup } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { ViewEmpty, ViewError, ViewFooter, ViewHeading, ViewStack } from '@molstar/ui/components/view/blocks';
import { ViewRow } from '@molstar/ui/components/view/row';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import {
  type CropBox,
  design,
  FramePreview,
  FullRow,
  handStyled,
  Pair,
  Panel,
  proposed,
  Side,
  Subtitle,
  Themes,
} from './support.js';

const meta: Meta = { title: 'Viewer/Design/Visual language/Examples', tags: ['!dev'] };
export default meta;
type Story = StoryObj;

const live = (content: () => Child): Story => ({ render: () => design(content) });

// ---------------------------------------------------------------------------------------------------------------------
// Fake data and the pieces the examples share

/** The common types (`viewerSpec.inspector.commonTypes`): the strip's shortcuts, by their icons. */
const reprTypes: SegmentedOption<string>[] = [
  { value: 'cartoon', label: 'Cartoon', icon: 'cartoon' },
  { value: 'ball-and-stick', label: 'Ball & stick', icon: 'ball-and-stick' },
  { value: 'spacefill', label: 'Spacefill', icon: 'spacefill' },
  { value: 'molecular-surface', label: 'Molecular surface', icon: 'surface' },
  { value: 'putty', label: 'Putty', icon: 'worm' },
];

/** Every type the registry has: the full choice, the type's select. */
const allTypes: [string, string][] = [
  ['cartoon', 'Cartoon'],
  ['backbone', 'Backbone'],
  ['ball-and-stick', 'Ball & stick'],
  ['carbohydrate', 'Carbohydrate'],
  ['ellipsoid', 'Ellipsoid'],
  ['gaussian-surface', 'Gaussian surface'],
  ['gaussian-volume', 'Gaussian volume'],
  ['label', 'Label'],
  ['line', 'Line'],
  ['molecular-surface', 'Molecular surface'],
  ['orientation', 'Orientation'],
  ['point', 'Point'],
  ['putty', 'Putty'],
  ['spacefill', 'Spacefill'],
];

/** Every color theme: the full choice, the theme's select; the swatches are the common ones (`Themes`). */
const allThemes: [string, string][] = [
  ['atom-id', 'Atom ID'],
  ['carbohydrate-symbol', 'Carbohydrate symbol'],
  ['chain-id', 'Chain ID'],
  ['element-index', 'Element index'],
  ['element-symbol', 'Element symbol'],
  ['entity-id', 'Entity ID'],
  ['hydrophobicity', 'Hydrophobicity'],
  ['illustrative', 'Illustrative'],
  ['model-index', 'Model index'],
  ['molecule-type', 'Molecule type'],
  ['occupancy', 'Occupancy'],
  ['partial-charge', 'Partial charge'],
  ['polymer-id', 'Polymer ID'],
  ['residue-name', 'Residue name'],
  ['secondary-structure', 'Secondary structure'],
  ['sequence-id', 'Sequence ID'],
  ['uncertainty', 'B-factor'],
  ['uniform', 'Uniform'],
];

/** Every size theme. */
const allSizeThemes: [string, string][] = [
  ['physical', 'Physical'],
  ['shape', 'Shape'],
  ['uncertainty', 'B-factor'],
  ['uniform', 'Uniform'],
];

const form = <P extends PD.Params>(params: P) => <ParamsForm form={new ParamsFormModel(params)} />;

const grey = Color(0x9aa3ad); // 154, 163, 173: the Uniform theme's color

const colorAndOpacity = {
  color: PD.Color(grey),
  opacity: PD.Numeric(1, { min: 0, max: 1, step: 0.01 }),
};

const quality = PD.Select('auto', [
  ['auto', 'Auto'],
  ['high', 'High'],
  ['medium', 'Medium'],
  ['low', 'Low'],
]);
const ignoreHydrogens = PD.Boolean(false, { label: 'Ignore hydrogens' });

/** A type's own params (fake, after Mol*'s), without opacity and size: the quick section has those. */
function typeParams(type: string): PD.Params {
  switch (type) {
    case 'spacefill':
      return {
        ignoreHydrogens,
        quality,
        detail: PD.Numeric(0, { min: 0, max: 3, step: 1 }),
        doubleSided: PD.Boolean(false, { label: 'Double sided' }),
      };
    case 'cartoon':
      return {
        tubularHelices: PD.Boolean(false, { label: 'Tubular helices' }),
        aspectRatio: PD.Numeric(5, { min: 0.1, max: 10, step: 0.1 }, { label: 'Aspect ratio' }),
        quality,
      };
    case 'ball-and-stick':
      return {
        ignoreHydrogens,
        linkScale: PD.Numeric(0.5, { min: 0, max: 1, step: 0.01 }, { label: 'Link scale' }),
        linkSpacing: PD.Numeric(1, { min: 0, max: 2, step: 0.01 }, { label: 'Link spacing' }),
        quality,
      };
    case 'molecular-surface':
      return {
        probeRadius: PD.Numeric(1.4, { min: 0, max: 10, step: 0.1 }, { label: 'Probe radius' }),
        ignoreHydrogens,
        resolution: PD.Numeric(0.5, { min: 0.01, max: 20, step: 0.01 }),
        quality,
      };
    default:
      return { quality };
  }
}

const tone = {
  saturation: PD.Numeric(0, { min: -6, max: 6, step: 0.1 }),
  lightness: PD.Numeric(0, { min: -6, max: 6, step: 0.1 }),
};

/** A color theme's params (fake, after Mol*'s). */
function themeParams(theme: string): PD.Params {
  switch (theme) {
    case 'uniform':
      return { color: PD.Color(grey), ...tone };
    case 'chain-id':
      return {
        palette: PD.Select('many-distinct', [
          ['many-distinct', 'Many distinct'],
          ['colorblind', 'Colorblind safe'],
          ['rainbow', 'Rainbow'],
        ]),
        ...tone,
      };
    case 'element-symbol':
      return {
        carbon: PD.Select(
          'chain-id',
          [
            ['chain-id', 'Chain ID'],
            ['element-symbol', 'Element symbol'],
            ['uniform', 'Uniform'],
          ],
          { label: 'Carbon color' },
        ),
        ...tone,
      };
    default:
      return tone;
  }
}

/** A size theme's params (fake). */
function sizeParams(theme: string): PD.Params {
  return theme === 'uniform'
    ? { value: PD.Numeric(1, { min: 0, max: 20, step: 0.1 }, { label: 'Size' }) }
    : { scale: PD.Numeric(1, { min: 0.1, max: 5, step: 0.1 }) };
}

/** A mapped param over a list (every choice), each case its own params (a group: its params button opens them). */
const mapped = (
  value: string,
  list: [string, string][],
  paramsOf: (key: string) => PD.Params,
  info?: { label?: string },
) =>
  PD.MappedStatic(value, Object.fromEntries(list.map(([key]) => [key, PD.Group(paramsOf(key))])), {
    ...info,
    options: list,
  });

const nameOf = (list: [string, string][], key: string | undefined) => list.find((o) => o[0] === key)?.[1] ?? '';

/**
 * A representation's inspector state: the quick section's sliders (the params touched most) and the full form, one
 * mapped param per choice (type, color theme, size theme: a select listing every choice, its params button opening that
 * choice's params). The type strip and the swatches are shortcuts that set the same fields as the selects.
 */
function inspectorModel(type = 'cartoon', theme = 'chain-id') {
  const quick = new ParamsFormModel({
    opacity: PD.Numeric(100, { min: 0, max: 100, step: 1 }),
    size: PD.Numeric(1, { min: 0, max: 3, step: 0.01 }),
  });
  const full = new ParamsFormModel({
    type: mapped(type, allTypes, typeParams),
    colorTheme: mapped(theme, allThemes, themeParams, { label: 'Color theme' }),
    sizeTheme: mapped('uniform', allSizeThemes, sizeParams, { label: 'Size theme' }),
  });
  const choose = (name: 'type' | 'colorTheme' | 'sizeTheme', key: string) => {
    const cases = (full.params[name] as PD.Mapped<any> & { map(k: string): PD.Any }).map(key);
    full.set(name, { name: key, params: PD.getDefaultValues((cases as PD.Group<any>).params) });
  };
  const type$ = derive(full.field('type'), (v) => v.name as string);
  const theme$ = derive(full.field('colorTheme'), (v) => v.name as string);
  return {
    quick,
    full,
    type: type$,
    theme: theme$,
    setType: (key: string) => choose('type', key),
    setTheme: (key: string) => choose('colorTheme', key),
  };
}
type InspectorModel = ReturnType<typeof inspectorModel>;

/** The header's action: the eye (the kind word, "Representation", is the view's `kind`). */
const eye = () => <Button variant="ghost" size="sm" icon={<Icon name="eye" />} title="Hide" />;

/** The quick section's units, after the sliders' numbers. */
const quickUnits = { opacity: '%', size: '×' };

/**
 * The type's shortcuts: a caption naming the current type, a unit, the common types (20 px icons in 32 px segments; md
 * at a docked group's least width, where five lg segments do not fit).
 */
const TypeQuick = (props: { m: InspectorModel; narrow?: boolean }) => (
  <FullRow>
    <Segmented
      label="Type"
      valueLabel={derive(props.m.type, (t) => nameOf(allTypes, t))}
      options={reprTypes}
      value={props.m.type}
      onChange={props.m.setType}
      iconOnly
      size={props.narrow ? 'md' : 'lg'}
    />
  </FullRow>
);

/** The color theme's shortcuts: a caption naming the current theme, a unit, the common themes' swatches. */
const ThemeQuick = (props: { m: InspectorModel }) => (
  <FullRow>
    <Swatches
      label="Color"
      valueLabel={derive(props.m.theme, (t) => nameOf(allThemes, t))}
      options={Themes}
      value={props.m.theme}
      onChange={props.m.setTheme}
    />
  </FullRow>
);

/** The quick section: the two strips with their captions, then the sliders touched most. */
const QuickSection = (props: { m: InspectorModel; narrow?: boolean }) => (
  <ViewStack>
    <TypeQuick m={props.m} narrow={props.narrow} />
    <ThemeQuick m={props.m} />
    <ParamsForm form={props.m.quick} units={quickUnits} />
  </ViewStack>
);

/** The inspector's body (B3): the quick section, then every param as the regular form. */
const InspectorBody = (props: { m: InspectorModel; narrow?: boolean }) => (
  <ViewStack>
    <QuickSection m={props.m} narrow={props.narrow} />
    <ParamsForm form={props.m.full} />
  </ViewStack>
);

/** The type strip alone (a counter-example's): the common types' shortcuts. */
const TypeStrip = (props: { value?: string }) => (
  <FullRow>
    <Segmented options={reprTypes} value={props.value ?? 'cartoon'} iconOnly size="lg" aria-label="Type" />
  </FullRow>
);

/** A row's eye, named by the row's thing, and its ⋯. */
const rowActions = (name: string, hidden = false) => (
  <>
    <Button
      variant="ghost"
      size="sm"
      icon={<Icon name={hidden ? 'eye-off' : 'eye'} />}
      title={`Visibility of ${name}`}
      pressed={!hidden}
      data-eye=""
    />
    <Button variant="ghost" size="sm" icon={<Icon name="ellipsis" />} title="More" />
  </>
);

const sizes: [string, string][] = [
  ['viewport', 'Viewport'],
  ['hd', 'HD'],
  ['full-hd', 'Full HD'],
  ['4k', '4K'],
  ['custom', 'Custom'],
  ['print', 'Print'],
];

// Counter-example styles (Don'ts only).
const accentText = 'color: var(--msui-accent);';

// ---------------------------------------------------------------------------------------------------------------------
// B1 to B11: each rule's Do and Don't

/** B1: a label only where the control's content does not say what it is. */
export const LabelsDoDont = live(() => (
  <Pair>
    <Side
      kind="Do"
      why={
        'The title names the node; a strip\'s caption names its current value ("Type Cartoon"): a label that says something. The icons and swatches carry none of their own; the sliders and the full form\'s selects have their labels.'
      }
    >
      {(() => {
        const m = inspectorModel();
        return (
          <Panel
            title="Polymer"
            kind="Representation"
            actions={eye}
            height={320}
            view={() => <InspectorBody m={m} />}
          />
        );
      })()}
    </Side>
    <Side
      kind="Don't"
      why={
        'A label on every row: "Show as" and "Color" repeat what the icons and swatches show, "Value" names nothing; the icons are the only way to the type, so the other ten types have none.'
      }
    >
      <Panel
        title="Polymer"
        height={320}
        view={() => (
          <ViewStack>
            <div class="msui-form">
              <span class="msui-label">Show as</span>
              <Segmented options={reprTypes} value="cartoon" iconOnly size="sm" aria-label="Show as" />
            </div>
            <div class="msui-form">
              <span class="msui-label">Color</span>
              <span style="color: var(--msui-text-muted);">
                {Themes.map((t) => (
                  <span
                    style={`display: inline-block; width: 18px; height: 16px; margin-inline-end: 2px; background: ${t.colors[0]};`}
                  />
                ))}
              </span>
            </div>
            {form({ value: PD.Color(grey), opacity: colorAndOpacity.opacity })}
          </ViewStack>
        )}
      />
    </Side>
  </Pair>
));

/** B2: the grid, the rhythm, and nothing touching. */
export const SpacingDoDont = live(() => (
  <Pair>
    <Side
      kind="Do"
      why="A caption and its strip a unit apart; two units between the strips and to the sliders; the sliders a row apart."
    >
      <Panel title="Polymer" height={260} view={() => <QuickSection m={inspectorModel()} />} />
    </Side>
    <Side
      kind="Don't"
      why="The strip's tiles touch the swatches, rows sit 12 and 20 apart, the fold sits on the last row."
      notes={[handStyled('margins and tile sizes set in place, off the rhythm.')]}
    >
      <Panel
        title="Polymer"
        height={260}
        view={() => (
          <div>
            <TypeStrip />
            <div class="msui-block" style="display: flex; gap: 2px;">
              {Themes.map((t) => (
                <span style={`width: 40px; height: 30px; background: ${t.colors[0]};`} />
              ))}
            </div>
            <div style="margin-top: 12px;">{form({ color: colorAndOpacity.color })}</div>
            <div style="margin-top: 20px;">{form({ opacity: colorAndOpacity.opacity })}</div>
            <Expandable title="Spacefill options">
              {() => form({ sizeFactor: PD.Numeric(1, { min: 0.1, max: 3, step: 0.1 }, { label: 'Size factor' }) })}
            </Expandable>
          </div>
        )}
      />
    </Side>
  </Pair>
));

/** B3: the title says what the thing is now; the params as the default form draws them; folds neutral. */
export const HierarchyDoDont = live(() => (
  <Pair>
    <Side
      kind="Do"
      why="The title names the node (the component), its kind muted beside the eye; each value once, in its caption; the quick section, then every param as the regular form: a select per choice, its params button opening that choice's own params in place. Nothing hidden behind a fold of its own."
    >
      {(() => {
        const m = inspectorModel();
        return (
          <Panel
            title="Polymer"
            kind="Representation"
            actions={eye}
            height={360}
            view={() => <InspectorBody m={m} />}
          />
        );
      })()}
    </Side>
    <Side
      kind="Don't"
      why={
        'A title "Cartoon" over a Spacefill: the value told twice, once stale; the params hidden behind folds of their own ("Spacefill options"), in the accent, counting what did not change.'
      }
      notes={[handStyled('the fold headings colored with the accent.')]}
    >
      <Panel
        title="Cartoon"
        kind="Representation"
        actions={eye}
        height={360}
        view={() => (
          <ViewStack>
            <QuickSection m={inspectorModel('spacefill', 'uniform')} />
            <ViewStack gap="sections">
              <Expandable title={<span style={accentText}>Spacefill options (3 at default)</span>}>
                {() => form(typeParams('spacefill'))}
              </Expandable>
              <Expandable title={<span style={accentText}>Uniform options (12 at default)</span>}>
                {() => form(tone)}
              </Expandable>
            </ViewStack>
          </ViewStack>
        )}
      />
    </Side>
  </Pair>
));

/** B4: one accent per surface, for the primary action and the picked thing. */
export const EmphasisDoDont = live(() => (
  <Pair>
    <Side kind="Do" why="The picked swatch has a thin ring, concentric with it; Apply is the only other accent.">
      <Panel
        title="Color by"
        height={240}
        view={() => (
          <>
            <ViewStack>
              <ThemeQuick m={inspectorModel('cartoon', 'uniform')} />
              {form(colorAndOpacity)}
            </ViewStack>
            <ViewFooter>
              <ActionFooter label="Apply" onApply={() => {}} />
            </ViewFooter>
          </>
        )}
      />
    </Side>
    <Side
      kind="Don't"
      why="A heavy accent box outweighs the swatches it marks; a count and a second button take the accent too."
      notes={[handStyled('the box around the picked swatch, the accent count, two primary buttons.')]}
    >
      <Panel
        title="Color by"
        height={240}
        view={() => (
          <>
            <ViewStack>
              <TypeStrip />
              <FullRow>
                <span style="display: flex; gap: var(--msui-space-1); align-items: center; min-height: var(--msui-header);">
                  {Themes.map((t) => (
                    <span
                      style={`width: 36px; height: var(--msui-row); border-radius: var(--msui-radius-sm); background: linear-gradient(90deg, ${t.colors.join(', ')}, ${t.colors[0]}); ${t.value === 'uniform' ? 'box-shadow: 0 0 0 2px var(--msui-surface), 0 0 0 5px var(--msui-accent);' : ''}`}
                    />
                  ))}
                  <span style={accentText}>3 changed</span>
                </span>
              </FullRow>
              {form(colorAndOpacity)}
            </ViewStack>
            <ViewFooter>
              <div style="display: flex; justify-content: end; gap: var(--msui-space-1); padding: var(--msui-space-1) var(--msui-inner);">
                <Button variant="primary">Reset</Button>
                <Button variant="primary">Apply</Button>
              </div>
            </ViewFooter>
          </>
        )}
      />
    </Side>
  </Pair>
));

/** B5: only `@molstar/ui`'s controls, the one that fits the param. */
export const ControlsDoDont = live(() => (
  <Pair>
    <Side
      kind="Do"
      why="Two words: a segmented picker; six sizes: a select; a range: slider and number; on/off: a labelled switch; a name: a text field."
    >
      <Panel
        title="Export"
        height={220}
        view={() => (
          <ViewStack>
            <FullRow>
              <Segmented
                options={[
                  { value: 'image', label: 'Image' },
                  { value: 'animation', label: 'Animation' },
                ]}
                value="image"
                aria-label="Export kind"
              />
            </FullRow>
            {form({
              name: PD.Text('1cbs-polymer'),
              size: PD.Select('full-hd', sizes),
              quality: PD.Numeric(0.9, { min: 0, max: 1, step: 0.01 }),
              transparentBackground: PD.Boolean(false, { label: 'Transparent background' }),
            })}
          </ViewStack>
        )}
      />
    </Side>
    <Side
      kind="Don't"
      why="Raw browser controls, unstyled and off the columns; six sizes crammed into a segmented picker that wants a select."
      notes={[handStyled('raw HTML input, select and checkbox, as a view would get them without the components.')]}
    >
      <Panel
        title="Export"
        height={220}
        view={() => (
          <ViewStack>
            <FullRow>
              <Segmented
                options={sizes.map(([value, label]) => ({ value, label }))}
                value="full-hd"
                aria-label="Size"
              />
            </FullRow>
            <div class="msui-form">
              <span class="msui-label">Name</span>
              <input type="text" value="1cbs-polymer" />
              <span class="msui-label">Size</span>
              <select>
                {sizes.map(([v, l]) => (
                  <option value={v}>{l}</option>
                ))}
              </select>
              <span class="msui-label">Transparent</span>
              <input type="checkbox" />
            </div>
          </ViewStack>
        )}
      />
    </Side>
  </Pair>
));

/** B6: rows are `@molstar/ui`'s rows, picked by the selected state alone. */
export const RowsDoDont = live(() => (
  <Pair>
    <Side
      kind="Do"
      why={'The picked row is the selected state, nothing else; "Show all (41)" is a muted row like the others.'}
      notes={[
        proposed(
          "a picked and a hovered state on ViewRow (aria-selected), as the select's and the command menu's rows have.",
        ),
      ]}
    >
      <Panel title="Scene" height={200} view={() => <SceneRows />} />
    </Side>
    <Side
      kind="Don't"
      why="An accent edge and a rounded box around the picked row: a second highlight; Show all as a boxed button."
      notes={[handStyled('the edge and the box around the row, the bordered button.')]}
    >
      <Panel
        title="Scene"
        height={200}
        view={() => (
          <div role="list" aria-label="Scene">
            <div style="border: 1px solid var(--msui-accent); border-radius: var(--msui-radius-lg); box-shadow: inset 3px 0 0 var(--msui-accent);">
              <ViewRow
                icon="structure"
                label="1CBS"
                description="3,624 atoms · 2 chains"
                trailing={rowActions('1CBS')}
              />
            </div>
            <ViewRow
              icon="cartoon"
              label="Polymer"
              description="137 residues"
              level={1}
              trailing={rowActions('Polymer')}
            />
            <ViewRow icon="ligand" label="Ligand" description="REA 200 | A" level={1} trailing={rowActions('Ligand')} />
            <div style="padding: var(--msui-space-2) var(--msui-inner);">
              <span style="display: inline-block; padding: 2px 8px; border: 1px solid var(--msui-line-strong); border-radius: var(--msui-radius-lg);">
                Show all (41)
              </span>
            </div>
          </div>
        )}
      />
    </Side>
  </Pair>
));

/** B7: docked panels are flat; only what floats is rounded and elevated. */
export const SurfacesDoDont = live(() => (
  <Pair>
    <Side
      kind="Do"
      why="Sections as wells (the default Expandable): a quiet surface each, a unit apart, nothing else boxed."
    >
      <Panel
        title="Lighting"
        height={240}
        view={() => (
          <ViewStack gap="sections">
            <Expandable title="Light" open>
              {() =>
                form({
                  ambient: PD.Numeric(0.4, { min: 0, max: 1, step: 0.01 }),
                  key: PD.Numeric(0.6, { min: 0, max: 1, step: 0.01 }),
                })
              }
            </Expandable>
            <Expandable title="Shadows">{() => form({ shadows: PD.Boolean(false) })}</Expandable>
            <Expandable title="Outline">{() => form({ outline: PD.Boolean(true) })}</Expandable>
          </ViewStack>
        )}
      />
    </Side>
    <Side
      kind="Don't"
      why="Invented boxes: each section a bordered, filled card of its own making, one with a shadow as if it floated."
      notes={[handStyled('the borders, fills, radii and the shadow.')]}
    >
      <Panel
        title="Lighting"
        height={240}
        view={() => (
          <ViewStack>
            <div style="padding: var(--msui-space-2) 0; border: 1px solid var(--msui-line-strong); border-radius: var(--msui-radius-lg); background: var(--msui-surface-raised); box-shadow: var(--msui-shadow-float);">
              <ViewHeading>Light</ViewHeading>
              {form({
                ambient: PD.Numeric(0.4, { min: 0, max: 1, step: 0.01 }),
                key: PD.Numeric(0.6, { min: 0, max: 1, step: 0.01 }),
              })}
            </div>
            <div style="padding: var(--msui-space-2) 0; border: 1px solid var(--msui-line-strong); border-radius: var(--msui-radius-lg); background: var(--msui-surface-raised);">
              {form({ shadows: PD.Boolean(false), outline: PD.Boolean(true) })}
            </div>
          </ViewStack>
        )}
      />
    </Side>
  </Pair>
));

/** B8: one icon set at its role's size; sentence case, verbs on buttons, numbers with units and separators. */
export const WordsDoDont = live(() => (
  <Pair>
    <Side kind="Do" why={'16 px object icons; "8 residues", "3,624 atoms"; a verb on the button; Mol* words.'}>
      <Panel
        title="Selection"
        height={180}
        view={() => (
          <ViewStack>
            <div role="list" aria-label="Selected">
              <ViewRow icon="structure" label="1CBS" description="3,624 atoms · 2 chains" />
              <ViewRow icon="cartoon" label="A 12–19" description="8 residues · 64 atoms" level={1} />
              <ViewRow icon="ligand" label="REA 200 | A" description="1 residue · 22 atoms" level={1} />
            </div>
            <ViewEmpty action={<Button>Make a component</Button>}>Keep these atoms as a component of 1CBS.</ViewEmpty>
          </ViewStack>
        )}
      />
    </Side>
    <Side
      kind="Don't"
      why="Icons at three sizes, Title Case, no separators, implementation words, a button that says nothing."
      notes={['Built from the same components, given the wrong sizes and words.']}
    >
      <Panel
        title="Selection Summary"
        height={180}
        view={() => (
          <ViewStack>
            <div role="list" aria-label="Selected">
              <ViewRow icon={<Icon name="structure" size={20} />} label="1CBS" description="3624 Atoms, 2 Chains" />
              <ViewRow
                icon={<Icon name="cartoon" size={12} />}
                label="Cell 3 (Transform)"
                description="8 Residues"
                level={1}
              />
              <ViewRow icon="ligand" label="REA/200/A" description="1 Residue" level={1} />
            </div>
            <ViewEmpty action={<Button>Submit</Button>}>Create Component From Selection.</ViewEmpty>
          </ViewStack>
        )}
      />
    </Side>
  </Pair>
));

/** B9: empty, loading and error, each drawn. */
export const StatesDoDont = live(() => (
  <Pair>
    <Side
      kind="Do"
      why="Empty says what goes here and how; loading is a skeleton in place; an error is a line with what to do."
    >
      <Panel
        title="Selection"
        height={300}
        view={() => (
          <ViewStack>
            <ViewHeading>Empty</ViewHeading>
            <ViewEmpty action={<Button>Turn on Select mode</Button>}>
              Nothing selected. Turn on Select mode or type a target.
            </ViewEmpty>
            <ViewHeading>Loading</ViewHeading>
            <Loading label="Loading the entities">
              <SkeletonRows count={2} />
            </Loading>
            <ViewHeading>Error</ViewHeading>
            <ViewError
              action={
                <Button variant="ghost" size="xs">
                  Open the Log
                </Button>
              }
            >
              1abc.cif: line 12 is not mmCIF.
            </ViewError>
          </ViewStack>
        )}
      />
    </Side>
    <Side
      kind="Don't"
      why="A centred line in a void, a spinner without words, an error box that says nothing to do."
      notes={[handStyled('the void, the spinner and the boxed error.')]}
    >
      <Panel
        title="Selection"
        height={300}
        view={() => (
          <div style="display: grid; grid-template-rows: 1fr auto auto; height: 250px; justify-items: center; align-items: center; gap: var(--msui-space-2);">
            <span style="color: var(--msui-text-subtle);">No data</span>
            <Icon name="loader-circle" size={20} />
            <div style="padding: var(--msui-space-2); border-radius: var(--msui-radius-lg); background: var(--msui-danger); color: white;">
              Error: undefined
            </div>
          </div>
        )}
      />
    </Side>
  </Pair>
));

/** B10: one density; the narrowest width keeps every rule. */
export const DensityDoDont = live(() => (
  <Pair>
    <Side
      kind="Do"
      why="At 180 px, a docked group's least: the title keeps its room and the kind word goes; labels take at most 40% and fade; the type strip steps down to md (five lg segments do not fit); the swatches wrap by whole tiles; a long name fades."
      notes={[
        'The narrow form: under about 120 px of value column the labels go over their values (a switch stays beside its label), and a slider narrower than about 120 px drops its track and keeps the number.',
      ]}
    >
      {(() => {
        const m = inspectorModel();
        return (
          <Panel
            title="Polymer"
            actions={() => <Button variant="ghost" size="sm" icon={<Icon name="eye" />} title="Hide" />}
            width={180}
            height={440}
            view={() => (
              <ViewStack>
                <InspectorBody m={m} narrow />
                <div role="list" aria-label="Scene">
                  <ViewRow icon="structure" label="Cellular retinoic acid-binding protein" description="3,624 atoms" />
                </div>
              </ViewStack>
            )}
          />
        );
      })()}
    </Side>
    <Side
      kind="Don't"
      why="Text scaled down to fit, a strip of fixed width running past the edge."
      notes={[handStyled('the 9 px type and the fixed-width strip.')]}
    >
      <Panel
        title="Polymer"
        width={180}
        height={280}
        view={() => (
          <div style="font-size: 9px; line-height: 12px;">
            <div class="msui-block" style="display: flex; gap: 2px; width: 240px;">
              {Themes.map((t) => (
                <span style={`flex: none; width: 44px; height: 24px; background: ${t.colors[0]};`} />
              ))}
            </div>
            <div style="padding: var(--msui-space-1) var(--msui-inner); white-space: nowrap;">
              Cellular retinoic acid-binding protein · 3,624 atoms
            </div>
          </div>
        )}
      />
    </Side>
  </Pair>
));

/** The same small panel content, for the theme pair. */
const ThemedContent = () => (
  <ViewStack>
    <FullRow>
      <Swatches options={Themes} value="secondary-structure" aria-label="Color theme" />
    </FullRow>
    <div role="list" aria-label="Scene">
      <ViewRow icon="structure" label="1CBS" description="3,624 atoms" trailing={rowActions('1CBS')} />
    </div>
  </ViewStack>
);

/** B11: light, dark and contrast from the tokens; data colors unchanged. */
export const ThemesDoDont = live(() => (
  <Pair>
    <Side
      kind="Do"
      why="The same panel in light and dark from the tokens alone; the swatches keep their colors, a thin edge on each."
    >
      <div style="display: flex; gap: var(--msui-space-1);">
        <Panel title="Light" theme="light" width={168} height={140} view={ThemedContent} />
        <Panel title="Dark" theme="dark" width={168} height={140} view={ThemedContent} />
      </div>
    </Side>
    <Side
      kind="Don't"
      why="Hard-coded white and grey: a glaring block in dark, and the white swatch vanishes on the white surface."
      notes={[handStyled('a hex background and text color, swatches without an edge.')]}
    >
      <Panel
        title="Colors"
        height={140}
        view={() => (
          <div style="display: grid; gap: var(--msui-space-2); padding: var(--msui-space-2) var(--msui-inner); background: #ffffff; color: #333333;">
            <div style="display: flex; gap: var(--msui-space-1);">
              {Themes.map((t) => (
                <span style={`width: 36px; height: 24px; background: ${t.colors[t.colors.length - 1]};`} />
              ))}
            </div>
            <span>1CBS · 3,624 atoms</span>
          </div>
        )}
      />
    </Side>
  </Pair>
));

// ---------------------------------------------------------------------------------------------------------------------
// Worked examples

const exampleNote = 'display: grid; gap: var(--msui-space-2); align-content: start;';
const noteText =
  'margin: 0; max-width: 340px; color: var(--msui-text-muted); font-size: var(--msui-text-xs); line-height: var(--msui-leading-xs);';

function Example(props: { notes: readonly Child[]; children: Child }) {
  return (
    <div style={exampleNote}>
      {props.children}
      {props.notes.map((n) => (
        <p style={noteText}>{n}</p>
      ))}
    </div>
  );
}

/** The inspector, redone: the representation's title and kind, the quick section, every param as the regular form. */
export const Inspector = live(() => {
  const m = inspectorModel();
  return (
    <Example
      notes={[
        "The title is the node the inspector is for (the component), its kind muted beside the eye; each value shows once, in its caption. Pick a shortcut or open a select: both set the same field, and the caption follows. A select lists every choice; the shortcuts are the common ones. The params button beside a select opens that choice's params in place.",
        "Opacity and size show their number with its unit (the form's `units`).",
      ]}
    >
      <Panel title="Polymer" kind="Representation" actions={eye} height={420} view={() => <InspectorBody m={m} />} />
    </Example>
  );
});

/** The scene rows of the Rows rule and the worked example: picked, hovered, hidden, a long name fading. */
function SceneRows() {
  return (
    <div role="listbox" aria-label="Scene">
      <ViewRow
        role="option"
        aria-selected="true"
        data-design-row=""
        icon="structure"
        label="1CBS"
        description="3,624 atoms · 2 chains · Assembly 1"
        trailing={rowActions('1CBS')}
      />
      <ViewRow
        role="option"
        aria-selected="false"
        data-design-row=""
        data-hovered=""
        icon="cartoon"
        label="Polymer"
        description="137 residues"
        level={1}
        trailing={rowActions('Polymer')}
      />
      <ViewRow
        role="option"
        aria-selected="false"
        data-design-row=""
        icon="ligand"
        label="Water"
        description="64 molecules"
        level={1}
        trailing={rowActions('Water', true)}
      />
      <ViewRow
        role="option"
        aria-selected="false"
        data-design-row=""
        icon="structure"
        label="Cellular retinoic acid-binding protein type II in complex with all-trans retinoic acid"
        description="2,104 atoms · 1 chain"
        trailing={rowActions('Cellular retinoic acid-binding protein type II in complex with all-trans retinoic acid')}
      />
      <div class="msui-row">
        <span class="msui-slot" />
        <span class="msui-label">Show all (41)</span>
      </div>
    </div>
  );
}

export const SceneRow = live(() => (
  <Example
    notes={[
      'From the top: picked (the selected state), hovered (the hover step), hidden (the eye off), a long name fading (hover it for the whole name).',
      proposed("a picked and a hovered state on ViewRow, as the select's and the command menu's rows have."),
    ]}
  >
    <Panel title="Scene" height={200} view={SceneRows} />
  </Example>
));

/** The selection summary with its folded action sections; one open, its Apply the only accent. */
export const SelectionSummary = live(() => (
  <Example
    notes={[
      "The title is the selection in Mol* words; Focus and the menu are the header's actions; one muted line per structure.",
      proposed("a subtitle under the view's title."),
    ]}
  >
    <Panel
      title="8 residues · 64 atoms"
      actions={() => (
        <>
          <Button variant="ghost" size="sm" icon={<Icon name="locate" />} title="Focus" />
          <Button variant="ghost" size="sm" icon={<Icon name="ellipsis" />} title="More" />
        </>
      )}
      height={380}
      view={() => (
        <>
          <ViewStack>
            <Subtitle>1CBS A 12–19</Subtitle>
            <ViewStack gap="sections">
              <Expandable title="Color, transparency, glow" open>
                {() =>
                  form({
                    color: PD.Color(Color(0xe7298a)),
                    transparency: PD.Numeric(0, { min: 0, max: 1, step: 0.01 }),
                    glow: PD.Boolean(false),
                  })
                }
              </Expandable>
              <Expandable title="Show as">{() => <TypeStrip value="ball-and-stick" />}</Expandable>
              <Expandable title="Make a component">{() => form({ name: PD.Text('A 12–19') })}</Expandable>
              <Expandable title="Measure and label">{() => form({ label: PD.Boolean(true) })}</Expandable>
              <Expandable title="Clipping">{() => form({ clip: PD.Boolean(false) })}</Expandable>
              <Expandable title="Superpose">{() => form({ onto: PD.Select('1cbs', [['1cbs', '1CBS']]) })}</Expandable>
            </ViewStack>
          </ViewStack>
          <ViewFooter>
            <ActionFooter label="Apply" onApply={() => {}} />
          </ViewFooter>
        </>
      )}
    />
  </Example>
));

/** The export card's output: the frame previewed and auto-cropped, its options, its footer. */
function ExportCard(props: { auto: boolean }) {
  const content: CropBox = { x: 0.29, y: 0.0393, w: 0.4335, h: 1290 / 1400 };
  const manual: CropBox = { x: 0.29, y: 0.0393, w: 0.6, h: 1290 / 1400 };
  const auto = new State(props.auto);
  const box = new State<CropBox>(props.auto ? content : manual);
  const viewport = [2000, 1400];
  const info = derive(
    box,
    (b) =>
      `${Math.round(b.w * viewport[0]).toLocaleString('en-US')} × ${Math.round(b.h * viewport[1]).toLocaleString('en-US')} px · PNG`,
  );
  return (
    <Panel
      title="Export"
      actions={() => <Button variant="ghost" size="sm" icon={<Icon name="x" />} title="Close" />}
      height={520}
      view={() => (
        <ViewStack gap="sections">
          <Expandable
            title="Image & animation"
            open
            footer={() => (
              <ActionFooter
                label="Download"
                info={info}
                onReset={() => {}}
                onApply={() => {}}
                secondary={{ label: 'Copy', onClick: () => {} }}
              />
            )}
          >
            {() => (
              <ViewStack>
                <FullRow>
                  <Segmented
                    options={[
                      { value: 'image', label: 'Image', icon: 'image' },
                      { value: 'animation', label: 'Animation', icon: 'clapperboard' },
                    ]}
                    value="image"
                    aria-label="Image & animation"
                  />
                </FullRow>
                <FramePreview aspect={viewport[0] / viewport[1]} content={content} auto={auto} box={box} />
                {form({
                  resolution: PD.Select('viewport', sizes),
                  format: PD.Select('png', [
                    ['png', 'PNG'],
                    ['jpeg', 'JPEG'],
                    ['webp', 'WebP'],
                  ]),
                  transparent: PD.Boolean(false),
                  axes: PD.Boolean(false),
                })}
              </ViewStack>
            )}
          </Expandable>
          <Expandable title="Camera">
            {() => form({ fov: PD.Numeric(45, { min: 10, max: 90, step: 1 }, { label: 'Field of view' }) })}
          </Expandable>
        </ViewStack>
      )}
    />
  );
}

/** The export card: Image | Animation at full width, the frame previewed with Auto-crop on, and after a drag. */
export const ExportTop = live(() => (
  <Example
    notes={[
      "Left: Auto-crop on (the default for Image): the dashed box fitted to the content with a small margin once the preview settles; the footer reads the cropped size. Right: after a drag of the box's edge: a manual crop, Auto-crop off; a press puts the box back on the content.",
      "Drag the handle on the box's right edge, or press Auto-crop. The canvas draws the frame's outline meanwhile (not shown here).",
      "The section is a well with its footer inside (Expandable's footer: set defaults, the size, Copy, Download). The preview (the frame, the crop box, Auto-crop) is the export view's own, drawn here by the page.",
    ]}
  >
    <div style="display: flex; flex-wrap: wrap; gap: var(--msui-space-5);">
      <ExportCard auto />
      <ExportCard auto={false} />
    </div>
  </Example>
));

const pickLevels: [string, string, IconName][] = [
  ['atom', 'Atom', 'pick-atom'],
  ['residue', 'Residue', 'pick-residue'],
  ['chain', 'Chain', 'pick-chain'],
  ['entity', 'Entity', 'pick-entity'],
  ['model', 'Model', 'pick-model'],
  ['operator', 'Operator', 'layers'],
  ['structure', 'Structure', 'structure'],
];

/** One of a single choice as menu rows: the current one in the picked state. */
function choiceRows(
  value: State<string>,
  group: string,
  options: readonly (readonly [string, string, IconName?])[],
  heading?: string,
): ToolbarMenuRow[] {
  return options.map(([id, label, icon], i) => ({
    id: `${group}-${id}`,
    label,
    ...(icon ? { icon } : {}),
    group,
    ...(heading && i === 0 ? { heading } : {}),
    choice: true,
    pressed: derive(value, (v) => v === id),
    run: () => value.set(id),
  }));
}

/** The canvas toolbar's groups: spin and the click mode | camera, expand | look | more. */
function canvasToolbar(): ToolbarGroup[] {
  const spin = new State(false);
  const select = new State(true);
  const level = new State('residue');
  const instances = new State('');
  return [
    {
      id: 'interact',
      label: 'Interaction',
      items: [
        { id: 'spin', icon: 'rotate-3d', title: 'Spin', pressed: spin, run: () => spin.set(!spin.value) },
        {
          id: 'mode',
          icon: 'mouse-pointer-click',
          title: 'Select: Residue',
          face: derive(level, (l): ToolbarFace => {
            const at = pickLevels.find((p) => p[0] === l);
            return { icon: 'mouse-pointer-click', title: `Select: ${at?.[1] ?? l}` };
          }),
          pressed: select,
          badge: derive(level, (l) => pickLevels.find((p) => p[0] === l)?.[2]),
          run: () => select.set(!select.value),
          menu: [
            ...choiceRows(level, 'level', pickLevels),
            ...choiceRows(
              instances,
              'instances',
              [
                ['atom', 'Atom'],
                ['residue', 'Residue'],
                ['chain', 'Chain'],
              ],
              'All instances',
            ),
          ],
        },
      ],
    },
    {
      id: 'camera',
      label: 'Camera',
      items: [
        {
          id: 'camera',
          icon: 'focus',
          title: 'Reset the camera',
          run: () => {},
          menu: [
            { id: 'reset', label: 'Reset', run: () => {} },
            { id: 'orient', label: 'Orient', run: () => {} },
            { id: 'align', label: 'Align axes', run: () => {} },
          ],
        },
        {
          id: 'expand',
          icon: 'maximize-2',
          title: 'Expand the viewport',
          run: () => {},
          menu: [
            { id: 'expand', label: 'Expand viewport', run: () => {} },
            { id: 'fullscreen', label: 'Fullscreen', icon: 'fullscreen', run: () => {} },
          ],
        },
      ],
    },
    {
      id: 'look',
      label: 'Look',
      items: [{ id: 'illumination', icon: 'sun', title: 'Illumination and look', run: () => {} }],
    },
    {
      id: 'more',
      label: 'More',
      items: [
        {
          id: 'more',
          icon: 'ellipsis',
          title: 'More',
          menu: [
            { id: 'export', label: 'Export', icon: 'image', hint: '⌘E', group: 'out', run: () => {} },
            { id: 'measure', label: 'Measure', icon: 'ruler', hint: 'M', group: 'tools', run: () => {} },
            { id: 'canvas', label: 'Canvas settings', icon: 'settings', group: 'tools', run: () => {} },
            { id: 'xr', label: 'Enter XR', icon: 'glasses', group: 'tools', disabled: 'No XR device', run: () => {} },
          ],
        },
      ],
    },
  ];
}

/** The canvas toolbar: one compact floating pill, hairlines between its groups, the picking level's menu open. */
export const CanvasToolbar = live(() => (
  <Example
    notes={[
      "One pill at the canvas's bottom right: icon buttons (32 px, 16 px icons), groups told apart by hairlines, raised and shadowed because it floats over the canvas. A corner mark: a press runs the button, hover (or ↑) opens its menu.",
      'The picking level: seven levels with their icons, the current one in the picked state, then "All instances". Hover the select button to open it again.',
      "The picking level is a badge on the select button's corner (Toolbar's `badge`); a press held, or on the badge or a corner mark, opens a button's menu.",
    ]}
  >
    <div
      ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      style="display: flex; align-items: flex-end; justify-content: flex-end; width: 560px; max-width: 100%; height: 400px; padding: var(--msui-space-3); border-radius: var(--msui-radius-lg); background: radial-gradient(circle at 40% 40%, #7570b3 0 10%, transparent 10.5%), radial-gradient(circle at 48% 50%, #1b9e77 0 14%, transparent 14.5%), #20242b;"
      data-msui-theme="dark"
    >
      <div
        ref={(el: HTMLElement) => {
          // The picking level's menu, open as the page loads (the example's point); it closes on a pointer leave.
          setTimeout(() => {
            const button = el.querySelector<HTMLElement>('[data-tip^="Select"], [aria-label^="Select"]');
            button?.focus();
            button?.dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowUp', bubbles: true }));
          }, 300);
        }}
      >
        <Toolbar groups={canvasToolbar()} grouping="separators" elevated menuSide="above" aria-label="Canvas tools" />
      </div>
    </div>
  </Example>
));
