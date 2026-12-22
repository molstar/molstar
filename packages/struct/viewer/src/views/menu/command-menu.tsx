/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The command menu's chunk (`loadCommandMenu`): `@molstar/ui`'s menu with the params form its Options fold draws.

import { CommandMenu as Menu, type CommandMenuProps } from '@molstar/ui/commands/command-menu/command-menu';
import type { CommandOptions } from '@molstar/ui/commands/command-menu/types';
import { LegendView } from '@molstar/ui/components/legend/color-legend';
import { OptionsForm } from '@molstar/ui/forms/params/options-form';

const Options = (o: CommandOptions) => <OptionsForm {...o} legend={LegendView} />;

export const CommandMenu = (props: Omit<CommandMenuProps, 'options'>) => <Menu {...props} options={Options} />;
