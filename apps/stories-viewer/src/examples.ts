/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The example stories (`examples/mvs-stories`), as the page lists them; the stories themselves come with the first opened.

export interface Example {
  readonly id: string;
  readonly title: string;
  readonly about: string;
  /** A picture of it, beside the page. */
  readonly picture: string;
}

export const Examples: readonly Example[] = [
  {
    id: 'kinase',
    title: 'BCR-ABL: a kinase out of control',
    about: 'How one fused protein drives a leukemia, and how a drug stops it.',
    picture: 'images/example-kinase.jpg',
  },
  {
    id: 'tata',
    title: 'TATA-binding protein',
    about: 'The protein that bends DNA to show where a gene begins.',
    picture: 'images/example-tata.jpg',
  },
  {
    id: 'motm1',
    title: 'Myoglobin',
    about: 'The first protein structure ever solved, with a narration.',
    picture: 'images/example-motm1.jpg',
  },
  {
    id: 'animation-example',
    title: 'Molecules in motion',
    about: 'A ligand finds its site: steps that move as they show.',
    picture: 'images/example-animation.jpg',
  },
  {
    id: 'audio-example',
    title: 'A story with sound',
    about: 'Narration that starts with a step, or from the text.',
    picture: 'images/example-audio.jpg',
  },
  {
    id: 'molql',
    title: 'Selections by MolQL',
    about: 'Components, colors and interactions picked by a query.',
    picture: 'images/example-molql.jpg',
  },
];

/** An example's document, named as it is listed; none by that id: it throws. */
export async function exampleStory(id: string): Promise<string> {
  const { Stories } = await import('@molstar/mvs-stories-example/stories');
  const story = Stories.find((s) => s.id === id);
  const listed = Examples.find((e) => e.id === id);
  if (!story || !listed) throw new Error(`There is no example "${id}".`);
  const built = story.buildStory() as { metadata: { title?: string } };
  return JSON.stringify({ ...built, metadata: { ...built.metadata, title: listed.title } });
}
