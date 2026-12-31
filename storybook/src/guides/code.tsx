/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A request and the code that answers it, as a slide shows both. The code is cut from the
// app's own source, so what is shown is what runs.

import type { Child } from '@molstar/ui/dom';
import antibodyAlignment from '@molstar/antibody-formats-example/src/alignment.ts?raw';
import antibodyFeatures from '@molstar/antibody-formats-example/src/features.ts?raw';
import antibodyMolecules from '@molstar/antibody-formats-example/src/molecules.ts?raw';
import antibodyStart from '@molstar/antibody-formats-example/src/start.ts?raw';
import canvasCode from '@molstar/double-helix-example/app/canvas.js?raw';
import stillCode from '@molstar/double-helix-example/app/page.js?raw';
import partsCode from '@molstar/double-helix-example/app/parts.js?raw';
import readyMadeCode from '@molstar/double-helix-example/app/ready-made.js?raw';
import tourCode from '@molstar/gramicidin-tour-example/app/app.js?raw';
import genomeFeatures from '@molstar/p53-genome-example/src/features.ts?raw';
import genomeProteins from '@molstar/p53-genome-example/src/proteins.ts?raw';
import genomeRing from '@molstar/p53-genome-example/src/ring.ts?raw';
import genomeStart from '@molstar/p53-genome-example/src/start.ts?raw';
import genomeFormat from '@molstar/p53-genome-example/src/targets-format.ts?raw';
import variantsCode from '@molstar/p53-variants-example/app/app.js?raw';
import practical from '@molstar/struct-practical-example/src/start.ts?raw';
import talkNumbers from '@molstar/imatinib-talk-example/app/numbers.js?raw';
import talkPictures from '@molstar/imatinib-talk-example/app/pictures.js?raw';
import talkCode from '@molstar/imatinib-talk-example/app/talk.js?raw';
import lessonCode from '@molstar/vitamin-a-lesson-example/app/app.js?raw';
import lessonWords from '@molstar/vitamin-a-lesson-example/app/lesson.js?raw';

const Codes = [
  variantsCode,
  tourCode,
  lessonCode,
  lessonWords,
  talkNumbers,
  talkPictures,
  talkCode,
  canvasCode,
  stillCode,
  partsCode,
  readyMadeCode,
  genomeFeatures,
  genomeProteins,
  genomeRing,
  genomeFormat,
  genomeStart,
  practical,
  antibodyAlignment,
  antibodyFeatures,
  antibodyMolecules,
  antibodyStart,
].join('\n');

const Names =
  /((?<!:)\/\/[^\n]*|\/\*[\s\S]*?\*\/)|('[^']*'|"[^"]*"|`[^`]*`)|\b(mount|structure|show|color|label|focus|background|on|distance|angle|words|update|mountSequence)\b(?=[(,\]])|\b(import|from|const|async|await|return|type)\b/g;

export function Code(props: { children: string }) {
  const out: Child[] = [];
  let last = 0;
  const text = props.children;
  for (const m of text.matchAll(Names)) {
    out.push(text.slice(last, m.index));
    out.push(<span class={m[1] ? 'c' : m[2] ? 's' : m[3] ? 'n' : 'k'}>{m[0]}</span>);
    last = m.index + m[0].length;
  }
  out.push(text.slice(last));
  return (
    <pre class="gt-code" tabIndex={0}>
      <code>{out}</code>
    </pre>
  );
}

/** A region of an app's own source, as it is, its indent taken off. */
function regionOf(name: string): string {
  const [m, other] = Codes.matchAll(new RegExp(`// #region ${name}\\n([\\s\\S]*?)\\n[ \\t]*// #endregion`, 'g'));
  if (!m || other) throw new Error(`${m ? 'More than one' : 'No'} region '${name}' in the apps' sources`);
  const lines = m[1].split('\n');
  const indent = Math.min(...lines.filter((l) => l.trim()).map((l) => l.search(/\S/)));
  return lines.map((l) => l.slice(indent)).join('\n');
}

export const Source = (props: { of: string }) => <Code>{regionOf(props.of)}</Code>;

export const Prompt = (props: { who?: string; children: string }) => (
  <blockquote class="gt-prompt">
    <span class="gt-who">{props.who ?? 'You ask'}</span>
    <p>{props.children}</p>
  </blockquote>
);
