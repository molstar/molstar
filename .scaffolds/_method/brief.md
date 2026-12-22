# Lane <ID>: <what it does, in a few words>

<!-- The template for a lane's brief, `execution/<work-id>/briefs/<id>-<slug>.md` (§briefs-name-checks): at most a page,
     and with what it names, the lane's whole context. A small change has none (loop, Size decides the process). Keep the
     lines that apply; delete the rest and the comments. -->

**Size**: <normal | core>. **Base**: `<commit>` of `<the work's branch>`, on `<prefix>/<lane>` in <worktree>, installed;
stop if `git log -1` shows another.

**Goal**: <what a person can do or a caller gets once it is in, and why; the maintainer's words where they asked.>

**Read first**: <the designs and specs by section, their sentence on the behaviour changed quoted, not restated; what
already works and is reused; the mock.>

**Items**, a commit at each:

<!-- Each with what proves it: a test by name that is red without it, an output, a use by hand. What an item says where
     it applies:
     - a feature: the shipped example or document that shows it without the person making one;
     - a removal: the design line it contradicts;
     - a shared part: every app that composes it, and what changes there; an app moved onto it behaves as before;
     - a public API: the case written as the calls a newcomer makes from the entries alone;
     - something drawn: the sizes, and the design or mock it is compared with; real boxes need a browser test;
     - a faster path with the same output: the old one kept in the tests as the oracle;
     - a value crossing units or pixel ratios: a test that crosses it;
     - a shared check: a planted case it must report. -->

1. **<item>**: <what, where>. Proof: <the test, the output, the use>.

**Files**: yours <files>; not yours <the hot files, other lanes' files, packages the work does not own>.

**Checks**: the touched test file, then `check edit`; the merge check is the orchestrator's. <A bound this lane can
move.> Red at the base: <none, or which>.

**Rules**: <the loop>, Always. A rule no source gives, or a design's sentence in the way: stop at that item and ask in
the report. A package's `_spec` changes with the behaviour, never to match the code. Files within §module-size. Logs and
scratch under the lane's own name, outside the repository. Reuse before a new helper.

**Report**, under <n> words: the commits; each item with its proof; the checks' exits; every expectation changed or test
removed, with why; every spec line rewritten; what was left out or refused; questions, each with a recommendation; the
hot-file changes and the changelog text it needs; what to look at.
