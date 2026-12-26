/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Unsupported } from '../table.js';

// ChimeraX's other commands. What only adorns is passed over with a warning, so one line never loses the picture; what
// would leave another picture than the one asked for is an error that says what is there instead. The names are the
// program's, so a command cut short is only read where nothing of the program's starts so too.

/** Commands that change how a picture is drawn, not what it shows, or the program around it: warned, passed over. */
export const ChimeraXAdorns: Readonly<Record<string, string>> = {
  lighting: 'Mol* keeps its own light; ambient occlusion and shadows are in the Scene panel’s look.',
  material: 'Mol* keeps its own material.',
  windowsize: 'The page sets the size of the view; `save` takes `width` and `height`.',
  cofr: 'The view turns about what it frames: `view ligand`.',
  log: 'What the commands say is in the Console.',
  wait: 'Each command is done before the next one starts.',
  ui: 'The panels are the viewer’s own.',
  tool: 'The panels are the viewer’s own.',
  mousemode: 'The mouse is the viewer’s own.',
  stop: 'Nothing goes on moving: each command is done at once.',
  preset: 'Looks are in the Scene panel; `style`, `cartoon`, `surface` and `color` draw each part.',
  echo: 'What the commands do is in the Console.',
  tile: 'Structures stay where they are: `matchmaker #2 to #1` lays one on another.',
  cd: 'Files are given with the script.',
  pwd: 'Files are given with the script.',
};

/** Commands not read whose `off` (`~clip`, `clip off`) leaves the picture as it is: warned, passed over. */
export const ChimeraXOffAlready: Readonly<Record<string, string>> = { clip: 'Nothing is cut away.' };

const edit = 'Mol* shows structures as they are; it does not change them.';
const maps = 'Load a map from the Volume panel.';
const compute = 'Mol* does not compute this from a command.';

/** Said where nothing here does it. */
const None = 'There is no command for it here.';

export const ChimeraXUnsupported: readonly Unsupported[] = (
  [
    { name: 'align', why: 'Atoms are not paired from a command.', hint: 'matchmaker #2 to #1 superposes by sequence.' },
    { name: 'rmsd', why: 'It is measured as structures are superposed.', hint: 'matchmaker #2 to #1 says it.' },
    {
      name: 'size',
      why: 'Mol* sizes the atoms of a whole component, not of the ones named.',
      hint: 'Set the size of a representation in the Scene panel.',
    },
    { name: 'fetch', why: 'ChimeraX opens an entry with open.', hint: 'open 1cbs' },
    { name: 'alphafold', why: compute, hint: 'open alphafold:P69905 opens a predicted structure.' },
    {
      name: 'hbonds',
      why: 'Hydrogen bonds are not drawn from a command.',
      hint: 'Show interactions in the Scene panel.',
    },
    { name: 'contacts', why: 'Contacts are not drawn from a command.', hint: 'Show interactions in the Scene panel.' },
    { name: 'clashes', why: compute },
    { name: 'interfaces', why: compute, hint: 'select /A :<5 & /B selects what is near.' },
    { name: 'crosslinks', why: compute },
    { name: 'pbond', why: 'Lines between atoms are measurements here.', hint: 'distance /A:45@CA /A:60@CA' },
    { name: 'volume', why: 'Maps have no commands here.', hint: maps },
    { name: 'fitmap', why: compute, hint: maps },
    { name: 'molmap', why: compute, hint: maps },
    { name: 'mlp', why: compute },
    { name: 'coulombic', why: compute },
    { name: 'shape', why: 'Shapes are not drawn from a command.' },
    { name: 'marker', why: 'Markers are not drawn from a command.' },
    { name: '2dlabels', why: 'Text over the view is not drawn from a command.' },
    { name: 'key', why: 'A color key is not drawn from a command.' },
    { name: 'clip', why: 'Cutting planes are not set from a command.', hint: 'Set clipping in the Scene panel.' },
    { name: 'nucleotides', why: 'Nucleotides are drawn as the cartoon has them.' },
    { name: 'worm', why: 'Worms are not drawn from a command.' },
    { name: 'altlocs', why: edit },
    { name: 'addh', why: edit },
    { name: 'delh', why: edit, hint: 'hide H atoms hides them.' },
    { name: 'dssp', why: 'Mol* reads or assigns secondary structure when it loads.' },
    { name: 'swapaa', why: edit },
    { name: 'swapna', why: edit },
    { name: 'build', why: edit },
    { name: 'bond', why: edit },
    { name: 'combine', why: edit },
    { name: 'split', why: edit, hint: 'Name a chain in a specification: /A' },
    { name: 'changechains', why: edit },
    { name: 'renumber', why: edit },
    { name: 'rename', why: 'Rename a structure in the Scene panel.' },
    { name: 'setattr', why: edit },
    { name: 'minimize', why: edit },
    {
      name: 'move',
      why: 'Moving the view or a structure is not read here.',
      hint: 'view frames, turn and zoom move it.',
    },
    {
      name: 'roll',
      why: 'The view does not go on turning from a command.',
      hint: 'turn y 90, or Spin in the Scene panel.',
    },
    {
      name: 'rock',
      why: 'The view does not go on turning from a command.',
      hint: 'turn y 90, or Spin in the Scene panel.',
    },
    { name: 'fly', why: 'Movies are not read here.', hint: 'Use snapshots.' },
    { name: 'morph', why: 'Movies are not read here.', hint: 'Use snapshots.' },
    { name: 'movie', why: 'Movies are not read here.', hint: 'Use snapshots, or export an animation.' },
    { name: 'coordset', why: 'Trajectories have no command here.', hint: 'Use the trajectory panel.' },
    { name: 'measure', why: compute, hint: 'distance, angle and torsion measure atoms.' },
    { name: 'info', why: 'Lists are not printed here.', hint: 'select says how many atoms a specification has.' },
    { name: 'sequence', why: 'Use the Sequence panel.' },
    { name: 'blastprotein', why: compute },
    { name: 'modeller', why: compute },
    { name: 'alias', why: 'New commands are not made by a command.' },
    { name: 'runscript', why: 'Python is not run.' },
    { name: 'toolshed', why: 'Nothing is installed from a command.' },
    { name: 'usage', why: 'help lists the commands.' },
    { name: 'exit', why: 'There is nothing to quit.' },
    { name: 'quit', why: 'There is nothing to quit.' },
  ] satisfies Unsupported[]
).map((u: Unsupported) => (u.hint ? u : { ...u, hint: None }));

export const ChimeraXUnsupportedByName: ReadonlyMap<string, Unsupported> = new Map(
  ChimeraXUnsupported.map((u) => [u.name, u]),
);
