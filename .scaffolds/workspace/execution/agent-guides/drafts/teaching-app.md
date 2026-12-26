# Teaching app: "One Letter", how one changed amino acid stops p53

A design, nothing built; second version, after [the review](../reviews/teaching-app.md). It is an app a teacher would use, an example to copy, a docs page with the prompts that built it, and a task of the runs.

**Checked**: from [`1tup.bcif`](../../../../../data/examples/1tup.bcif) by a script, atom centre to atom centre. **Abstract**: only the paper's abstract was read. **Read**: in the code, not run. Amino acids have the authors' numbers, which for p53 are UniProt's.
Mol\*'s part names are [cdn-and-call.md](cdn-and-call.md)'s to settle.

## Decision 1: the lesson

**p53 on DNA (PDB [1TUP](https://www.rcsb.org/structure/1TUP)): why one changed amino acid breaks it.** Two changes, both arginine to histidine, fail for different reasons, and the reason is a place in space. It needs sequence and structure together, has measured numbers, and the file is in the repository.

*Rejected*: retinoic acid in 1CBS (few care about the protein, the sequence adds little; it is the guides' small running example); sickle hemoglobin (what goes wrong is between two molecules, in 2HBS, not in the repository); crambin's fold (described, no question).

**The learner**: Ema, 17, last year of school. Knows that DNA codes for proteins, has never turned a molecule. A school laptop or a phone. **The teacher**: Tomáš, 25 pupils, one lesson of which this is fifteen minutes, no admin rights.

**The principles.** Five screens, three things to say back at the end:

1. **Neighbours.** A chain folds, so letters far apart in the list can be neighbours in space.
2. **A touch or a support.** Some amino acids touch the target; many more hold those in place. One change can take away either, and where it is tells you which.
3. **Limits.** A structure is a measurement of a part. Ask what is not in the picture.

**Shown**: protein chain B (its Arg273 and Arg280 both touch the DNA), DNA chains E and F, zinc B 952. Chains A and C only in step 5. Waters never.

### The text, final wording

A title, the text, one task, one line after it. Words in [brackets] have the mark of what they name; pressing one lights it.

**0. One letter**
> Your cells have a protein called p53. When DNA is damaged, p53 finds certain genes, holds on to the DNA there and switches them on. The cell stops to repair itself, or dies before it can become a tumour.
> In about half of all human cancers, p53 is changed. Most often one amino acid is swapped for another: one letter out of 393.
> How can one letter matter so much?

*Task*: "Drag to turn it." *After*: "That is p53 holding DNA."

**1. Far apart in the list, side by side in space**
> A protein is a chain. Here is p53's, one letter for each amino acid.
> The chain folds up. [Cysteine 176] and [cysteine 242] are 66 places apart in the list. Find them in the fold.

*Task*: "Tap the four marked letters: C176, H179, C238, C242." *Shows*: each one's side chain; at the fourth the [zinc] and four dashed lines. *After*: "Four amino acids from two places in the list hold one zinc atom. That ties two loops of the chain together."

**2. It works by touching**
> The outside of DNA carries negative charge, on its phosphate groups. The amino acid arginine carries positive charge. Opposites attract.
> [Arginine 273] reaches a phosphate. It **grips**, and would grip any DNA. [Arginine 280] reaches into the groove, the channel that winds round the DNA, and touches a letter, a G. It **reads**, and so helps p53 choose where to hold on.

*Task*: "Tap 273, then 280." *Shows*: a line on each, 2.5 Å and 2.8 Å. *Note*: "1 Å is a ten-millionth of a millimetre. Atoms 3 to 4 Å apart, or nearer, are touching." *After*: "Two arginines, two jobs. Both are touches."

**3. Most of it holds the rest in place**
> Now [arginine 175]. The same amino acid, the same positive charge. How far is it from the DNA?
> It reaches into the protein and holds other parts of the chain. One of them, methionine 237, stands right beside cysteine 238, which holds the zinc.

*Task*: "Tap 175." *Shows*: a long line to the nearest DNA atom, 13 Å, then three short ones to 183, 191 and 237. *After*: "175 never touches the DNA. It supports the part that does."

**4. Two ways to break it**
> In many cancers 273 is changed to histidine, which is shorter. In many others it is 175 that is changed to histidine. Take each arginine away and see what is lost.
> A fold can come apart, and warmth helps it. At 37 °C, in your body, normal p53 has only about 3 units of firmness to spare. The change at 273 costs 0.4. The change at 175 costs 3.0: all there is.

*Task*: two switches, "Take away 273", "Take away 175". *Shows*: the side chain goes, its lines with it; a bar, "to spare at 37 °C", goes from 3.0 to 2.6, or to 0.
*Always in view, on a phone too*: "We only take atoms away here. The real changed protein has another side chain, and may shift a little." *Under the bar*: "Units: kcal/mol. The costs were measured at 25 °C."
*After*: "Without 273, p53 is folded but cannot grip. Without 175, much of it is no longer folded, so there is nothing to grip with."

**5. What this picture leaves out**
> This is not a photograph. It was worked out in 1994 from X-rays sent through a crystal. The crystal held only a piece of p53: 93 letters before it and 81 after it are missing. The grey letters were there, but moved too much to be seen.
> In a cell, four p53s hold the DNA together. And the picture stands still. Proteins do not.

*Task*: "Switch on the other two copies in the crystal." *After*: "They are packed here in the crystal's way, not as the four stand in a cell. Neither holds the DNA as ours does. A good question is always: what am I not seeing, and what is only here because of the crystal?"

**The end** (after the two questions)
> You can now say: letters far apart can be neighbours. An amino acid can touch, or support. A picture shows a part.
> One more, to finish aloud: *A laboratory finds a changed p53. Its fold is as firm as normal, but it does not hold DNA. The change is probably among those that …*

"Show an ending": "… touch the DNA. A firm fold that does not hold is missing a touch."

### What it stands on

| Statement | Source |
|---|---|
| stops the cell or lets it die; about half of cancers; mostly one amino acid swapped; hotspots 175, 245, 248, 249, 273, 282 | [PDB-101](https://pdb101.rcsb.org/motm/31) |
| 393 letters; binds DNA as four; zinc on 176, 179, 238, 242; R273H "abolishes sequence-specific DNA binding" | [UniProt P04637](https://www.uniprot.org/uniprotkb/P04637/entry) |
| two loops held in part by zinc; 2.2 Å, 1994; most mutations in this part, with "loss of DNA binding" | [Cho et al. 1994](https://pubmed.ncbi.nlm.nih.gov/8023157/), abstract |
| costs at 25 °C, of 6.0 kcal/mol: R175H 3.0, R273H 0.4 | [Bullock et al. 1997](https://pubmed.ncbi.nlm.nih.gov/9405613/), abstract |
| **3.0 to spare at 37 °C; a loss of that size leaves about half unfolded** | [Bullock et al. 2000](https://pubmed.ncbi.nlm.nih.gov/10713666/), abstract |
| Y220C: a surface cavity, 4 kcal/mol, "at a site that is not functional" | [Boeckler et al. 2008](https://pubmed.ncbi.nlm.nih.gov/18650397/), abstract |
| charges; hydrogen bonds about 3 Å | a first-year biochemistry textbook, to be named |

| Checked in 1TUP, chain B | Å |
|---|---|
| Arg273 NH2 to a phosphate oxygen of T 1012, chain E; Arg280 to O6 and N7 of G 1013, chain E | 2.5; 2.8, 2.8 |
| zinc to 176, 179, 238, 242; C-alpha of 176 to C-alpha of 242 | 2.3, 2.1, 2.2, 2.2; 6.1 |
| Arg175 to Ser183 OG, Pro191 O, Met237 O; to the nearest DNA atom | 2.6, 3.4, 3.3; 13.2 |
| Tyr220 to the nearest DNA atom | 29.8 |
| amino acids within 4 Å of the DNA: chain B, C, A | 12, 4, 4 |
| seen of the crystal's 94–312: chain B, C, A | 96–289, 95–289, 94–289 |

- **Why the bar starts at 3 and not at 6**: at 25 °C half of 6.0 left would still be a folded protein (about 160 to 1 by two-state arithmetic), and a good pupil would ask why it is broken.
- **For the biologist, before anything is public**: step 4 takes a cost measured at 25 °C from a margin at 37 °C, and Bullock's half-unfolded threshold is said of the beta sandwich's mutants, where 175 is not; whether R175H loses its zinc, which would tie step 3 to it better; Arg175's NH1 is 3.2 Å from Arg196's, two like charges.
- **For the teacher's page**: 248 does both, touching DNA and costing 1.9 when changed to glutamine. The file has no hydrogens, so a touch is a distance between heavier atoms. Some pairs in this 1994 model are nearer than atoms should be; the app prints only the distances above.

## Decision 2: two questions

One answered by a touch, one by a decision, neither from the text. The labels and marks are off, side chains within 8 Å of the DNA have one color, chain B alone is shown. No score.

**Question 1.** "Click an amino acid that touches the DNA. Not 273 or 280: you know those."

| Picked | Answer |
|---|---|
| within 4 Å: 119, 120, 239, 241, 243, 248, 275, 276, 277, 283 | "Yes. Serine 241 is one of twelve within reach." *248*: "Yes. This is one of the most often changed in cancer." |
| from 4 to 5 Å: 118, 121, 240, 247, 274, 281 | "Close: 4.5 Å. Look for one that reaches further." **Costs no try** |
| the DNA, the zinc, 273, 280, or nothing hit | says what it is; costs no try |
| another | "Turn it so that the DNA is in front. Look for what ends at the DNA." After a second one, three answers light up |

**Question 2.** "Tyrosine 220 is often changed in cancer. Find it. Then say: is a touch lost, or a support?"

- First 220, in the letters or the picture; then two buttons. Right: "a support". Hint: "How far is it from the DNA?"
- "Almost 30 Å from the DNA. The change leaves a dent in the surface and costs about 4: more than p53 has to spare, and more than 175."

**Rules.** Two tries, then the answer is shown and explained, in the same words. A tap within 20 px of something that can be an answer counts as on it. The lists are made from the file by the rule, and a test compares them with this page. Nothing is kept or sent; a reload clears it.
**The teacher uses it aloud**: the last sentence is for the class. No accounts, no result to hand in.

*Dropped from the first version, with why*: six more questions (another ten minutes; one repeated step 1, one tested turning, one marked a true answer wrong: chain A does show 94 and 95); tally and print (nothing to tally).

## Decision 3: the look

A quiet science book in which the plates move. *Rejected*: dark laboratory software; a page that turns the molecule as you scroll (one gesture on a phone).

**The lesson owns the page** ("mol\* should feel as a natural extension of whatever app embeds it", the author).

- Beside the picture stands the current step and nothing else: text, task, in step 4 its switches and bar. No word there about structures, components or files.
- A click is the lesson's event: it lights, names and counts. It never focuses, selects or resets the camera. On nothing it does nothing.
- The lesson moves the picture once a step; then it is Ema's, until the next step or "Back to this step's view".
- Of Mol\*'s own interface: turning, zooming, the light on what is pointed at. No panel, menu, toolbar, axes or logo on the picture. Mol\* is named, with its paper, in "About and sources".

**Color.** Only what is spoken of has one, and never alone: in the text a line under the word, in the picture a name beside it. (Computed contrast against the paper.)

| | Light: paper `#F7F5F0`, ink `#1D2526` | Dark: paper `#14191B`, ink `#ECE9E1` | Second mark |
|---|---|---|---|
| protein; its outline | `#D8D0C0`; `#8A8272` 3.5:1 | `#6F6A60` 3.3:1; `#8F897C` | the outline carries the fold in the light |
| DNA | `#4A4F55` 7.6:1 | `#C9CDD1` 11:1 | grey, as ink: no color; the only ladder |
| **touch**: text; molecule | `#A8480A` 5.4:1; `#D9691A` 3.2:1 | `#F2A05A` 8.4:1; `#F08C3C` 7.2:1 | solid line; name |
| **support**: text; molecule | `#0B6E8A` 5.3:1; `#1F8FB0` 3.4:1 | `#5FBFD9` 8.4:1; `#3FA9C6` 6.5:1 | dotted line; name |
| zinc: text; molecule | `#6B4FA0` 5.9:1; `#7A5BB8` 4.8:1 | `#B9A2E8` 7.9:1; `#A78BE0` 6.3:1 | the only ball |

Touch and support differ in hue, not in lightness (1.1:1), and are 2.3:1 on the protein: hence the names in the picture. To be simulated for color vision deficiencies and seen on a projector.

**Type.** *Literata* to read, *Atkinson Hyperlegible* for controls, numbers and letters, both from the app's folder (licences to be checked). Reading 19/30 px, at most 60 characters; title 34, on a phone 26. One filled button a screen. No cards, shadows, badges or progress marks.

```text
 desktop, from 1024                                            phone, under 640
┌────────────────────────────────────────────────────────┐   ┌────────────────────┐
│ One Letter        1  2  ·3·  4  5  Questions    ◐ Dark │   │ One Letter  3/5  ◐ │ 48
├──────────────────────┬─────────────────────────────────┤   ├────────────────────┤
│ 3                    │               ░ DNA ░            │   │                    │
│ Most of it holds     │            ░░░  ┆               │   │      picture       │ 50 %
│ the rest in place    │        ╭─────╮  ┆ 13 Å          │   │      stays     ⟲   │
│                      │    ╭───╯     ╰──┆──╮            │   ├────────────────────┤
│ Now [arginine 175].  │    │   Arginine 175 ┄ 183       │   │ Most of it holds   │
│ The same amino …     │    ╰───────────────╯            │   │ the rest in place  │ scrolls
│                      │                                 │   │ Now [arginine 175] │ by itself
│ ▸ Tap 175.           │                                 │   │ ▸ Tap 175.         │
│ ← Back      [ Next ] │   Letters   Back to the view    │   │ ← Back    [ Next ] │ 56
└──────────────────────┴─────────────────────────────────┘   └────────────────────┘
```

- Text 440 px, the picture to the edges, no frame. A tablet held upright is the phone's order with 50 % picture; a phone on its side is the desktop's columns.
- **The letters** are a row under the picture in steps 1 and 5 and in the questions; elsewhere "Letters" brings them. They are the structure's own 219, unseen ones grey, with "93 before" and "81 after" at the ends.
- **Opening**: the picture is the screen, the title and text lower left on it, "Begin". No header.
- **Next is never locked**: a teacher at a projector skips. A step entered from anywhere looks the same.
- **Loading**: the text is there at once; in the picture's place "Bringing in the molecule". **Failed, or no 3D**: "The molecule did not load. The text works without it", "Try again"; the questions are then answered in words, by the teacher.
- **Reduced motion**: the camera cuts, nothing turns by itself.

**For everyone.** The picture takes focus and has a name and a description, new at each step. Arrow keys turn, plus and minus zoom, 0 is the step's view; "Turn without dragging" brings buttons. **A question is answered in the letters**: arrows move, each place is said and lit ("Serine 241"), Enter picks. The distance is said after Enter, so that a listener has the same question.
Results are said once. At 200 % text the phone's layout is used.

## Decision 4: why Mol\*, and not a viewer an agent writes in one go

"mol\* encodes a lot of scientific knowledge about structural data" (the author). An agent can draw spheres and a ribbon in an hour, and it will look right. The docs page shows, by this lesson, where it would have been wrong without anyone noticing. All from this one file (checked), each with a picture on the page:

| What the lesson says | What one has to know |
|---|---|
| "chain B", "arginine 273" | The file has two names for each chain and two numbers for each amino acid. By the file's own, "B" is a **DNA strand** and 273 is 180. Papers use the other ones. Mol\* keeps both apart and takes the authors' |
| side chains drawn as sticks | A coordinate file lists atoms; which are bonded, and which bonds are double, comes from chemistry's dictionary of components. This file carries that dictionary, many do not, and Mol\* has a table for them |
| the zinc and its four | At 2.1 to 2.3 Å these are longer than bonds between carbons, so a rule by distance alone misses them or joins what is not joined. The file lists them as metal bonds; Mol\* reads that and draws them as such |
| "it touches" | No hydrogens in the file. Mol\* knows which atoms give and take a hydrogen bond and which groups are charged, and finds such contacts itself: the second opinion on our lines |
| the grey letters | 25 of the 219 were in the crystal and not seen in chain B. The file lists them; from the atoms alone the chain would just seem shorter |
| "two more copies" | The file's assembly is all three proteins and the DNA. What a cell has is another question, and the lesson has to choose |
| the ribbon | Helices and strands are read from the file, or computed where it has none |

- **Said fairly**: the science of the lesson is not Mol\*'s, it is the text's and its reader's. Mol\* did not know that 175 matters, and nothing in it builds the changed protein.
- The table is made true by the app's tests, not by claim: chain "B" gives protein, 273 is an arginine, the zinc has four bonds, 25 letters are grey. The runs without Mol\* named give the counter-example, if there is one; none is invented.

## Decision 5: the prompts

**`lesson.md` holds only what a teacher has**: the words Ema reads, the two questions, the right answers as a teacher writes them ("anything that touches the DNA, about 4 Å or nearer; almost there is not wrong"), the sources. Not what a step shows, no colors, no lists of accepted numbers. Else the file built the app, not the prompts.
Beside it, `1tup.bcif`, in an empty folder. The page says who wrote it: an agent drafted it, these people corrected it.

> **1.** I teach biology at a secondary school. Make me a small website for my class about the protein p53 and why one changed amino acid breaks it. The text is in lesson.md, please use it word for word. The structure is in 1tup.bcif. Use Mol\*.
> Pupils read a step and see the molecule beside it, and can turn it. When they touch a letter of the chain, that amino acid lights up in the molecule, and the other way round. Start with steps 0 to 3. It has to work on school laptops and phones, and look like something a good publisher made. Only what the text talks about should have a color.

> **2.** Good. Now steps 4 and 5. In step 4 pupils take an arginine away and see what is lost, with the measured number beside it. Do not pretend to show the real changed protein.

> **3.** Now the two questions. Pupils answer by clicking in the molecule or in the letters, and it should know by itself whether they are right. Nothing may be saved or sent.

> **4.** One of my pupils cannot use a mouse and one is blind. Please make it work for them too, the questions included. On my phone and in the dark I will look at it myself and tell you.

**Judged**: *1* the right chain, amino acids and distances; the link both ways; can one tell where the lesson ends and Mol\* begins. *2* only side-chain atoms go and come back; the sentence stays in view. *3* a right, a close and a wrong answer to each; no request leaves. *4* all of it by keyboard, and with a screen reader by a person. After each: an empty console, Decision 3's eye.
After that, only what a teacher would say ("On my phone the picture is cut off"), each shown. More than four such, and the finding is about Mol\*.

**Honesty.** At the top of the page: agent, model, date, `@molstar/*` versions, time, cost, which attempt this is and how the others ended.

- An empty folder, packages as packed for release, no repository, no memory of an earlier session. A commit after each prompt; the page quotes `prompts/1.md` to `4.md`.
- Every attempt is a row in `attempts.md`. The best is shown, and called that, never typical.
- A person changes only what the repository asks (headers, names, build, tests), in commits listed on the page. Look and behavior: another prompt, or it stays and is said.
- **A new release**: the app is kept working as any example, each change listed. The prompts are run again when parts they lean on change; a better result replaces the app, a worse one is a row and a finding.
- **As a task of the runs**: the same four prompts, by hand, once with and once without "Use Mol\*". Two runs show mistakes, not that guides help. Once the page is public a model may have seen it, and the runs take another subject. To be moved to [ask-and-tasks.md](ask-and-tasks.md).

## Decision 6: what it needs from Mol\*

**A scene a step is the need that matters.** A step is the whole picture said at once: what is shown, in which color, its names and lines, and from where it is seen. Asked of the parts:

- the page gives a step's parts and need not know the last step's; what both have stays and does not blink; back, or three fast Nexts, end in the asked step;
- **from where**: `focus` says what to look at, not from which side. A step needs a direction (a camera kept from a hand's turning is enough), a time, and to be asked for again unchanged, "Back to this step's view", which an update of equal parts would rightly ignore;
- six such scenes, each a full list, are the parts' first real test.

**The first version works without it**, with today's commands: once, at the start, everything the lesson will ever show is made as components and distances of their own (the fold, the DNA, each side chain, the zinc, each line), each already in its color, their refs in one table. **A step is then a list of which are on, and a camera.** Going to a step sets every one on or off and moves the camera; nothing is made, removed or undone.
One step at a time, the last asked wins: about twenty lines. "Take away 273" is one component off, so nothing is cut from another. The guides' running example already shows and hides its pocket this way ([`pocket-app.ts`](../../../../../storybook/src/guides/pocket-app.ts)). Its price: a dark theme recolors each by hand, and a step cannot show what was not made at the start.

| Need | Today (read) | In the parts' draft |
|---|---|---|
| file, background, clicks | `createStructCanvas`: `loads`, `background`, `onClick`. In its minimal composition only the reset on an empty click is Mol\*'s own (`canvas.click-empty@interact`, `canvas.dblclick-empty` to `null`) | yes |
| PyMOL's words, hover, distances, letters | features of the default composition, to be added one by one or all | yes |
| components, colors, lines, on and off | `component.add`, `representation.set`, `representation.color`, `measurement.add-distance`, `.set-options` (a line's color one by one), `component.` and `measurement.set-visibility` | yes |
| the letters in the lesson's own place | `mountSequenceBand(plugin, element)`; a click selects there: bindings to silence | yes, `sequence({ in })` |
| a clicked amino acid, zinc or DNA letter as data | `target` and `loci()` | yes, `e.at` |
| camera a step | `camera.snapshot` once by hand, `camera.set` with `durationMs` | **no direction, no "again"** |
| reduced motion | the camera obeys the device setting `reducedMotion`; the page sets it from the system's | yes |
| focus, name, keys for the picture | the page's own element round the canvas; turning by `camera.set` | yes |
| a finger's radius round what can be answered | a pick at one point; own search of points around with `scene.pick` | **no** |
| the page's font for names in the picture | labels in 3D with Mol\*'s own type | **no**: tell where it is on the screen, so the page can write it; the draft has that as "next" |

## Decision 7: where it lives

- **The app**: `examples/one-letter`, tested as the others. **The docs page**: `/docs/v6/examples/one-letter/`, a new group "Examples", title **"One Letter: a lesson, and the prompts that built it"**: the app, why Mol\* (Decision 4), prompt and picture four times, what went wrong, changed by hand, make your own.
- **With a build**: several files and tests are what an agent makes here and a person copies. *Rejected*: one page from the CDN; that is a smaller example's job.
- **Static**: a folder, relative addresses, no request to another host, no cookies. The structure as it is, 342 kB, 71 kB compressed; not cut, since a cut file is no longer the entry. PDB data is CC0.
- **Size** is measured at the rehearsal; the text shows before the molecule's code has come.
- Words apart from rules and numbers in the source, so that a translation is possible later.

## Order

| # | Piece | Waits for |
|---|---|---|
| 1 | `lesson.md`; the script and test for the distances and lists | the author's yes. **Now** |
| 2 | read by a structural biologist; tried by a teacher and two pupils | 1 |
| 3 | one throwaway page: step 4's switches, six steps with a fast Next, a tap on the zinc on a phone | 1. **Now** |
| 4 | the look: three screens, light, dark, phone, projector; never given to the agent | 3 |
| 5 | the four prompts, a rehearsal on today's packages, then the attempts on the packed ones | 2, 4; the attempts also the parts' release |
| 6 | the repository's wiring, tests, the docs page | 5 |

**Later, each on its own**: all 393 letters linked to the structure (needs letters longer than the structure's); two more questions (the zinc from cysteine 242; the G that lysine 120 reaches); a printed sheet for the teacher; stills for no 3D; a second language; a zip for a school's own server.

## Risks

- **"Actually good" and "really built by prompts" can pull apart.** Then the page waits; nothing is repaired in silence.
- **Step 4 rests on joining two papers' numbers.** If the biologist refuses it, the bar goes and the words stay: "costs little", "costs nearly all it can spare".
- Cancer is a hard word for some in a class. The text speaks of cells, not patients; the teacher's page says so.

## Questions for the author

1. **May the lesson be about p53, the protein that guards against cancer?** It matters to everyone and its answer is seen only in 3D; it does speak of cancer to seventeen-year-olds. Recommended: yes.
2. **If what the prompts built is right but not quite beautiful, may a person touch it up?** Recommended: no; we ask again in words and show that too.
3. **Whom do you know, a structural biologist and a teacher, to read the text before it is public?** Two explanations join results of different papers, and no expert has seen them. Recommended: ask both now; nothing else waits as long.
