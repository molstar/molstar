# Review: the teaching app, "One Letter" ([`drafts/teaching-app.md`](../drafts/teaching-app.md))

2026-12-24. **Run**: throwaway scripts over [`1tup.bcif`](../../../../../data/examples/1tup.bcif), atom centre to atom centre, no hydrogens. **Read**: the code at the places cited, in a tree others
were editing; four abstracts through Europe PMC and PDB-101's page, each as a tool's summary, not the papers. **Not run**: anything in a browser or on the plugin. *Known, not looked up* says so.

**Verdict: the subject and the lesson are right; build it after the changes below.** The numbers are nearly all true. The weakest point is the one explanation the lesson is for: step 4 does not
say why 175 fails. As a product it is a good lesson with too much machinery round it: half the questions, a letter row from the file and no automatic judge of the view in step 3 make it smaller and better.

The brief for this review says "two exam questions"; the draft has eight. M4 says what I would keep.

## Must change

### M1. Step 4's explanation has a hole

"175: … the fold has lost half its strength. Both let go of the DNA." The numbers are at 25 °C (Bullock 1997). At 3.0 kcal/mol and 25 °C more than 99 % of the molecules are still folded
(my arithmetic, two states: e^(3.0/0.59) ≈ 160 to 1). So half the strength, at that temperature, breaks nothing; a good pupil asks "half is left, why is it broken?", and the page has no answer.

The answer is body temperature. Bullock, Henckel and Fersht 2000 (PMID 10713666, abstract) puts the normal core domain at 3.0 kcal/mol at 37 °C, and calls a loss of that size the threshold where about half
is unfolded. 175's loss is 3.0. So:

> At room temperature the fold can afford the loss. In the body, at 37 °C, normal p53 has only about 3 to spare, and the change at 175 costs about 3. Much of it falls apart.

It joins a loss measured at 25 °C to a margin at 37 °C, so the biologist reads this sentence first. Then:

- The bar says "at 25 °C" and shows the margin at 37 °C as a mark. A bar that only halves teaches the wrong thing.
- "Lost half its strength" goes from step 4, question 5 and question 7.
- "Both let go of the DNA" is one mechanism for 273 and another for 175. Say "273 cannot hold. 175 often is not folded to hold."

### M2. Step 5 suggests that the crystal shows three of the four

It says p53 holds DNA "as a group of four" and at once switches on chains A and C. A pupil sees three proteins on DNA and concludes: three of the four. The file says otherwise:

| Chain | Amino acids within 4 Å of the DNA | Arg273, Arg280 to the DNA |
|---|---|---|
| B | 12 | 2.5, 2.8 Å |
| C | 4 (120, 121, 241, 248) | 4.9, 4.4 Å |
| A | 4 (101, 165, 167, 168), none of them the lesson's | 12.1, 13.3 Å |

A lies against B (over 100 atom pairs within 4 Å) and touches the DNA with its other side. **Say**: "The crystal has two more copies. They are packed here in the crystal's way, not as the four stand in a cell." It is
also a better example of principle 5 than missing letters.

### M3. Question 8 marks a true answer wrong, and a built-in row cannot be clicked there

- Accepted is "1–95 and 290–393". Chain A shows 94 and 95, chain C shows 95, and step 5 has just switched both on. **Do**: the question says "with one copy shown" and the scene is B alone, or 94 and 95 give a neutral
  answer that costs no try.
- In Struct\*'s own sequence, unseen residues are `inert` on purpose: no hover, no drag paint ([`sequence/runtime.ts:173-174`](../../../../../packages/struct/plugin/src/features/sequence/runtime.ts)). Whether a click passes was not run.
- It needs no 3D and no thought: the letters are grey. Cut it (M4), or make it step 5's task.

### M4. Eight questions are too many, and three do not test what they say

Fifteen minutes was the promise. The lesson is six screens; eight questions with two tries are another ten to fifteen (my estimate).

| # | Finding | |
|---|---|---|
| 1 | Step 1's own task again: the same four were tapped ten minutes before. Answerable from memory | cut |
| 2 | Good, needs the picture. Unfair at the edge, see below | **keep** |
| 3 | A nice act, but it tests turning, not a principle; the hardest one by keyboard, on a phone and without 3D | cut, or make it a task in step 5 |
| 4 | The best: find, measure by eye, decide. The rule "far from the DNA, so a support" is step 3's | **keep** |
| 5 | Step 1's zinc from the other end. Fair | spare |
| 6 | Good, but Lys120 is the poorest ground: its N is 2.4 Å from O6 of G 1108, too short to be real, with a high B factor (50). Never print that distance | spare |
| 7 | Tests the idea, no picture. Step 4's last line gives the answer | keep as a closing sentence to complete, not counted |
| 8 | M3 | cut |

**Two questions, 2 and 4**: one answered by a touch, one by a decision; both principles that matter, both impossible from the text. No score, no "six of eight", no tally. With 5 and 6 it is four, if the author wants more.

**Question 2's edge.** Accepted is "nearest atoms within 4 Å", while step 2 taught "about 3 Å". In chain B:

- At about 3 Å (under 3.3): 119, 120, 241, 276, 277, beside 273 and 280. At 3.4 to 3.9: 239, 243, 248, 275, 283.
- Just outside: **274 (4.0)**, **247 (4.5)**, **281 (4.5)**. 247's side chain and 281's do end toward the DNA, so they fit the hint "a side chain that ends at the DNA" as well as 239 does (3.8, a carbon). 276's nearest is its
  backbone, against the hint.

No pupil can see 3.8 from 4.5. **Do**: up to 4 Å is right; from 4 to 5 Å says "Close: 4.5 Å. Look for one that reaches further", and costs no try. The same class of answer for a near miss on a phone.

### M5. The picture's colors do not carry the meaning

Computed from the draft's own table; only the *text* colors were checked there (5.3:1 and 7.7:1 hold).

- **The protein on the paper is 1.4:1** in the light (`#D8D0C0` on `#F7F5F0`). "Nearly the same hue" is a fine idea, but at a projector the fold is gone, and steps 1 and 3 are about the fold. The thin outline must
  carry it: aim at 3:1 for the outline.
- **DNA and support are the same grey value**: `#7C93B2` against `#2596B4` is 1.1:1, blue beside blue. Step 3 asks to tell exactly these two apart, "175" and "the DNA". Orange against blue is safe; blue against teal is not.
  Make DNA a neutral slate or ink, which also keeps the promise that only what is spoken of has a color.
- Orange on the protein is 2:1, teal 2.3:1. The second mark (line, label) is needed *in the picture*, not only under the word.

### M6. Step 3's automatic "seen" is cut

"Done when nothing hides 175 or the DNA's near side": nothing in the plugin or the viewer gives a residue's place on the screen (searched, none found), "near side" has no definition, and dimming half the scene changes what hides
what. A pupil who sees both and is told nothing thinks it is broken. **Do**: the task is "Tap 175. How far is the DNA?", and the line of 13 Å appears. It is also the lesson's point; a turn is not.

## Science: what was checked

**Right**, all from the file: chain B 96–289 without a gap (194); chains A 94–289 and C 95–289; the construct 94–312; zinc B 952 at 2.3, 2.1, 2.2, 2.2 Å; C-alpha 176 to 242, 6.1; Arg273 NH2 to OP2 of T 1012, 2.5; Arg280 to G 1013, 2.8 and 2.8;
Arg175 to 183, 191, 237 at 2.6, 3.4, 3.3, to the DNA 13.2; it does point sideways (85° from the nearest DNA atom); Tyr220 to the DNA 29.8; the ten of question 2; question 6's two Gs; the axis and the 128°; 2.06 Å for 273–281; 71 kB
compressed; 1 Å in millimetres; 199 of 393 letters not seen, so "half" is right. By the abstracts: 6.0 at 25 °C and the five losses; 4 kcal/mol and 75,000 for Y220C; 2.2 Å and "two loops" for Cho.

**To correct or soften**

| Text | Finding |
|---|---|
| Step 3: 175 "holds other parts", with lines to 183, 191, 237 | True of the file. But NH1 of 175 is also 3.2 Å from NH2 of Arg196, two like charges: nothing for Ema, something for the biologist |
| Step 2: 280 "touches a letter, a G" | It also is 3.1 Å from a second G, F 1109, on the other strand. "A G" is fine; do not say "one" |
| Question 2's *(248)*: "changed more often in cancer than any other" | PDB-101 says so. Other counts put 175 or 273 level or ahead (*known, not looked up*). "One of the most often changed" loses nothing |
| Question 4's "the fold becomes much weaker" | 4 kcal/mol: more than 175's 3.0. Say it: the farthest one costs the most |
| Step 0: "The cell stops to repair itself, or dies before it can become a tumour" | Fine at 17 |

**The file does not contain**: the other 199 letters; any changed protein; a fourth copy; hydrogens (so "touch" is a distance between heavy atoms); alternative positions; the mutants' shapes.

**Not checked**: UniProt's page; "R273H abolishes binding"; the full papers; that R175H loses its zinc (*known, not looked up*: widely reported, and it would make step 3's link from 175 to the zinc much stronger; ask the biologist).

## Teaching

| Principle | Needs 3D? | |
|---|---|---|
| 1 Neighbours | yes | the best use of letters and picture together |
| 2 Touch | yes | two jobs of one amino acid: good |
| 3 Support | yes | 13 Å must be *seen*: draw it (M6) |
| 4 Two ways | partly | the picture shows what is lost; the reason is a number (M1) |
| 5 Limits | the copies yes, the letters no | M2 |

- **Taking atoms away can mislead**: histidine is not "nothing". The sentence beside the picture is right and must stay in view on a phone, not scrolled off.
- **Five principles in fifteen minutes** is one too many to say back. 3 and 4 are one thought (a support, and what happens without it). Keep the five screens; the last screen names three: neighbours, touch or support, limits.
- **Words**: "kcal/mol" comes with no meaning. "Strength of the fold (kcal/mol)" once, then bare numbers. "Phosphate groups" is known at 17; "groove" is not: point at it.

## The look

It reads as something someone would build: text that owns the page, a click that is the lesson's event, no panels. Keep that section as it is. Three things pull it toward a demo:

- **The permanent row of 393 letters** on every step. Only steps 1 and 5 use it. On a phone it takes 80 px of a column that already gives 44 % to the picture. Show it in 1, 5 and question 2 or when asked; the keyboard way needs it reachable, not visible.
- **Three ways to turn** (drag, four buttons, keys) with a legend on the canvas. The buttons come with the first Tab or a "Turn without dragging" control.
- The header's hollow dots for undone tasks are a progress tracker nobody asked for.

## Feasibility

| Need | Exists | Finding |
|---|---|---|
| canvas alone, file, background, click | yes, [`canvas.ts:60`](../../../../../packages/struct/viewer/src/canvas.ts) | its built example is 680 kB before compression; most code is in further files, not measured |
| the click is the page's | easier than the draft says | the minimal spec has no focus or selection, and a binding whose command is missing does nothing ([`bindings.ts:129-137`](../../../../../packages/struct/plugin/src/events/bindings.ts)). Only the reset on an empty click is left: two keys (`:35`, `:39`). With focus composed, the draft is right |
| PyMOL's words | default only ([`languages.ts:37`](../../../../../packages/struct/plugin/src/selection/languages.ts)) | compose that one feature into the minimal spec |
| hover both ways, a surface of the page's own | yes, `hover.set({ surface })` ([`hover/index.ts:45`](../../../../../packages/struct/plugin/src/features/hover/index.ts)) | needs the hover feature |
| dashed distances | yes ([`measurement/index.ts:204`](../../../../../packages/struct/plugin/src/features/measurement/index.ts)) | options for all of them are only the unit and `textColor` (`:73`); the line's color is one by one |
| a side chain gone and back | yes ([`representation/index.ts:59-61`](../../../../../packages/struct/plugin/src/features/representation/index.ts)) | the cut bond is untried: try it first, step 4 is this |
| **reduced motion** | **the draft names the wrong thing** | `followReducedMotion` starts and stops a story's playback ([`playback.tsx:104`](../../../../../packages/struct/viewer/src/playback.tsx)), not the camera. The camera reads `settings.device.reducedMotion` ([`camera/index.ts:108`](../../../../../packages/struct/plugin/src/features/camera/index.ts)): the page sets it from the media query, one line |
| **the row of letters** | **mostly yes** | the structure's own sequence shows the 219 of the construct with unseen ones grey (`runtime.ts:160-169`). 393 needs a second sequence and a mapping. For what the lesson says, "93 letters before, 81 after" as text at the ends is enough |
| a scene a step | no | the real gap. Six scenes, each a full list, are the best test the parts can get |
| canvas takes focus, has a name, turn by | no: no `tabindex` in the canvas's or the plugin's sources | the page can wrap the canvas in a focusable element with a label, and turn by `camera.set`. Needed in Mol\* in the end, no blocker |
| a residue's place on the screen | no | gone with M6 |

**The smallest version that is still good**: the opening and five steps; one file; minimal spec plus PyMOL, hover, measuring and sequence; the structure's own letters; two questions; the page's own wrapper for focus and keys; text without 3D
(no stills made at the build). Out of the first version: 393 letters, stills in Node, print and tally, the zip, the second language, automatic "seen".

**Order**: before the look, one throwaway page with three things: step 4's switch, six scenes with a fast Next, and a click on the zinc on a phone.

## The prompts

- **1 and 2 are a teacher's**, except "the npm packages": a teacher does not say that, and it hides whether an agent finds the way. Say "Use Mol\*". The run without Mol\* named stays.
- **3 is half a developer's**: "The program must check the answer itself, from the structure" is a specification. A teacher says "It should know by itself whether they are right". Shorter with two questions.
- **4 is right and moving**, but "please look at it yourself on a phone and in the dark" asks for a thing a teacher would do. "On my phone …" after looking is the honest form.
- **`lesson.md` carries more than a teacher has**: accepted lists by atom distance, scenes, colors by meaning. If it holds the *Sees* lines and the lists, the prompts did not build the app, the file did. Give only the words Ema reads, the questions, the right
  answers as a teacher writes them, the sources. The page says what was in it and links it.
- The honesty section is strong. **Add**: who wrote `lesson.md` (an agent drafted it), since the page says "a teacher brings the content".

## Accessibility and phones

- The zinc and a side chain are small under a finger. A tap needs a radius of its own (about 20 px) and the nearest *asked* thing within it; the draft's 24 px is for buttons only.
- "One finger turns" and "tap picks" need a moved-by threshold; a phone at 44 % height makes misses common. A miss that hits nothing never costs a try.
- "The distance is said to all" with every residue ("Serine 241, side chain, 3 Å from the DNA") gives question 2 away to a listener. In the questions say the name and the direction, the distance after Enter. Or accept it, and say so to the teacher.
- 44 % picture, 80 px letters, 48 px header and 56 px footer leave about 190 px of text on a 667 px phone (my sum): six lines at 30 px. Another reason to hide the letters where a step does not use them.
- "At 200 % the phone's layout" is right. Test it at a projector too.

## Length

356 lines for one small app. Cut to about 180: the prose under "Decision 3" that a person drawing the screens will redo; "The other screens" but for loading and failing; Decision 6's zip, translation and offline; Decision 5 to a list of the six things no lane has;
the runs' part of Decision 4 to `ask-and-tasks.md`. The lesson's text and its sources stay whole.

## Only the author can answer

1. Two questions, or up to four, or the eight? I recommend two, 2 and 4.
2. The letters: the structure's own 219, now, or all 393 of the protein, which waits for something new in Mol\*? I recommend 219.
3. Who is the biologist? M1's sentence and step 5's should not be public before they have read them.
4. May `lesson.md` say what each step *shows*, or only what the pupil reads? It decides what the prompts prove. I recommend only what the pupil reads.
