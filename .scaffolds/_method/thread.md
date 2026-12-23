# Thread <ID>: <what it settles, in a few words>

<!-- The template for a thread, `execution/<work-id>/threads/<id>.md`: work the author drives step by step in one session
     (a look, a try, a measure, a verdict), where a lane would run a brief out of sight. For a question the eye decides,
     a prototype that may be dropped, or a tuning of defaults. A lane fits a known change of several items; a thread
     fits a question whose answer shapes the change. Delete the comments as the sections fill. -->

<!-- Written as it goes, summarized: each step's entry says what was learned, a few lines, so a later reader does not
     repeat it. Not a transcript: the author's words quoted only where they decide something, a short clause. Why: a
     record rebuilt at the end from memory loses the dropped tries, and a verbatim log is not read. -->

**Started from**: <the author's observation, a short quote>. **Base**: `<commit>`. **Status**: <open | closed at
`<commit>`>. **Lane id**: <the id its brief and findings row use at the close>.

## Question

<!-- What the thread is to settle, one or two sentences. Rewritten in place as it shifts, the earlier form kept as one
     "Was:" line, so the turn is visible. -->

## Steps

<!-- Numbered, appended, one per try that taught something (not per tool call):
     `n. **<what was tried>**: <the result: a figure, or what the author saw>. <kept | dropped | course changed>:
     <why, a clause>. <where it lives: a commit, a patch or file outside the repository by its full path, or none>.`
     A step that broke something names the break and its fix. Why: dropped tries are the thread's cheapest lesson.
     A step runs only what shows its own result: the try's one test or measure, seconds to a minute; no suite, review
     or scaffold check, which are the Close's; a longer run in the background, never holding the next step. Why: the
     author waits on each step. -->

1. **<try>**: <result>. <verdict>: <why>. <where>.

## Handed to lanes

<!-- Mechanical work a step leaves (a port to the other backend, tests moved to a new default, a measurement sweep, a
     split of a large file) goes to a lane, so the session goes on with the author: a short brief from `brief.md` (the
     items, the proof, the files it owns), a row here, a findings row at its merge. Only what needs no judgement by eye
     is handed over; a lane that meets a choice reports it instead of making it. While the lane runs, the session does
     not touch its files. Its branch merges into the thread's head before the close; the close's tests run after the
     merge. Why: the author's time goes to the questions, and the mechanical tail runs beside them.
     A row: `- **<lane id>** (<brief path>): <what>; owns <files>; <running | merged `<commit>` | dropped: why>.` -->

## Decisions

<!-- A line each, as made: `- **<decision>** (the author: "<short quote>"): <the evidence, a figure>; landed in <a
     commit, a spec section, a default>.` A decision of the agent's own says so instead of quoting. The close carries
     these into the design and the specs. -->

## Measures

<!-- First, before Steps' first try: the case measured on the representative data by a script of about a minute (frame
     times, long tasks, where the time goes, what is made again); the plan follows its profile. Why: a profile moves
     the plan more often than a guess. Then the tools the thread made to judge (a temporary test, a script, a scene)
     and their figures, by full path; each kept outside the repository or promoted to a test, said which. A visual
     trade-off a metric scores is decided by the author from images at the default level beside the scores; a metric
     that disagreed with the eye is a line here. Why: a score alone has picked what looked worse. -->

## Close

<!-- When the author says done, in this order, each a line here:
     0. every lane it handed work to merged or dropped, its findings row written;
     1. the tests the thread's commits reach: the test files importing a changed module, found by a search, run at
        their lanes (not a subset picked by hand), with counts and exit codes; a failure already red at the base listed
        once as the base's, neither fixed nor counted here;
     2. every new option tested across its range, not only at its default (a rule fitted to one value hides there),
        and every path taken only past a limit (a buffer's size, a fallback, an empty level) forced in a test of its
        own, at a small scale, by a setting that lowers the limit (the data at hand may never reach it);
     3. one fresh review of the thread's diff by an agent that did not write it, its findings fixed or answered;
     4. the records: the brief written from the steps (its items the kept and dropped tries), the findings row
        answering each, the design's decisions and defaults, the specs, the followups;
     5. the scaffold's checks, and the thread's own: each commit since the base named in a step or decision, each
        decision quoting the author or marked the agent's, no open-ended loop in a test (a synchronous loop outlives the
        test's timeout). -->
