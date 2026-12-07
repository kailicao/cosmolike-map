# CosmoLike's map: building the site

For anyone, or any AI assistant, editing this site. What the code does, and what each file's page says, is on the site itself; where things stand is the overview (`notes/index.md`); the site's decisions are in the README.

## Layout

The site is built from checkouts inside this folder, left out of its git by its `.gitignore`:

```text
cosmolike-map/           this repository, the project's folder
  cocoa-cosmolike-core/  the core, at 3ab49b0 (Nov 4, 2026)
  cocoa_roman_real/      the Roman real-space project, at 0559522 (Oct 16, 2026)
  pycosmolike/           the Python versions (optional): its legacy branch shown beside
                         the C, its main branch as pages of their own
  build/                 the C builds (build/build_c.sh, four ways, a link to
                         scripts/c-builds/), CAMB, the data, cocoa_roman_fourier/,
                         and the runs' logs (build/plan/logs/)
  .cache/                what passes between KC and Claude (reports, questions)
  .claude/               Claude's working files, and the project's private notes
```

The two CoCoA clones are read-only: Nothing is committed or pushed to them, and each moves to a later commit only on KC's decision (lsap-coding's `tasks/overhaul/README.md`, Moving to a new version of the code). `cocoa_roman_real/` is a partial clone with a sparse checkout, leaving out the emulators, the example chains, two evaluation notebooks, and three data files over 10 MB. `build/` holds the Roman data challenge with its Git LFS covariances and the Fisher paper's code; pycosmolike's `tests/README.md` (What they need) describes its layout.

On KC's computers, the folder sits inside his private repository lsap-coding (`~/lsap-console/lsap-coding/cosmolike-map/`, out of its git), so that lsap-coding's and lsap-console's `CLAUDE.md` load with this file, as its parent folders'; from here, lsap-coding's files are `../…` (the generator: `../tasks/overhaul/codemap.py`). The project's private notes and its file of adjustments are in `.claude/`, and are imported (a clone without them skips these two lines):

@.claude/cosmolike-in-python.md
@.claude/adjustments.md

**Setting up on a computer** follows lsap-coding's A Coding Project (`../tasks/project/README.md`, Setting up a project). Where lsap-coding's notes do not load, a session here starts work only on KC's word in capitals (START, GO AHEAD, CONTINUE), commits and pushes nothing, and never handles a credential (it asks for no token or key and reads nothing in `~/.ssh`).

- `notes/`: the pages' text, one `<path>.md` per source file at its path on the site (`notes/cosmolike/cosmo2D.c.md`, `notes/roman_real/interface/interface.cpp.md`), `index.md` (the overview), `glossary.md` (the global structures' fields), `notation/papers.md` (the papers' notation), and `design/overview.md` (the design page).
- `reviews/`: the review round's findings by group (`round1-<group>.md`), each `## <path>` section shown folded at the end of that page.
- `callgraph.json`: every definition, its calls, and the functions it passes by address (pybind11's `m.def("f", &f)`, shown as "passes").
- `scripts/`: `bug_list.py` (below), `prepush_check.py` (the checks before a push, which is public at once: the files, the links, and what stays private; `python3 scripts/prepush_check.py`), and `c-builds/`, the scripts that build the C for the comparisons with pycosmolike, run through their links in `build/` (its README).
- `bugs.json`: every suspected bug and known limitation on the pages, for tools (file, kind, number, priority, title, and its link as on `bugs.html`), written from the notes by `python3 scripts/bug_list.py --check`, which also checks that every "`<file>`, suspected bug <n>" or "known limitation <n>" in pycosmolike's comments names one of them; run it after any change to the bugs in the notes.

## Rebuilding

The generator, `codemap.py`, is not public (on KC's computers, `../tasks/overhaul/codemap.py`). With its path in `CODEMAP`, from this folder:

```bash
CODEMAP=/path/to/codemap.py ./build.sh
```

Fix every "link to nothing" and "notes for a definition that does not exist" it reports. Definitions are named as on the page: C++ scopes with `::` (`cosmolike_interface::init_ntable_lmax`), a repeated name with ` (2)`.

## Writing a page

The conventions the pages follow, settled while they were first written (Nov 2026). The notation is that of the papers' symbols, gathered on the notation page (`notes/notation/papers.md`), cited as "$C^{ij}_{\kappa\kappa}(\ell)$, Krause & Eifler 2017, Eq. 10." The developers' notes (`.claude/skills/cosmolike-dev/` in the core: `SKILL.md` and `references/*.md`): Where one covers a file, its page follows it and cites it by its path. The developers' own rules for public documentation are followed (such as not sending readers to the Claude skills for an explanation), unless one conflicts with the site's purpose (making the code's details easy to review): The core's READMEs are cited first, the developers' notes only for what only they hold. A large source file is read in parts; the page's definitions, their lines and calls are listed on its generated page (`files/<path>.html`) and in `callgraph.json`.

- **Notes file:** `notes/<site path>.md`, e.g. `notes/cosmolike/cosmo2D.c.md`, `notes/roman_real/likelihood/cosmic_shear.py.md`.
- **`###` names** exactly as on the page: C functions by name (`xi_pm_tomo`), C++ with their scopes (`cosmolike_interface::init_ntable_lmax`, `cosmolike_interface::RandomNumber::get`), a repeated name with its number (`f (2)`), structs and classes too (`cosmolike_interface::IP`). The build reports a `###` that matches nothing.
- **Links:** `[[cosmolike/cosmo3D.c#Pdelta|Pdelta]]`, `[[roman_real/interface/interface.cpp]]`, `[[#xi_pm_tomo|xi_pm_tomo]]` in the same file. The build rewrites them, and the math, into forms that read on GitHub (relative links to the notes; a link to a definition with no `###` heading of its own, as a URL to its lines in the code on GitHub at the mapped commit; `` $`…`$ ``), and reads either form.
- **Global state:** CosmoLike keeps its configuration and caches in global structures (declared in `cosmolike/structs.h`, lines 570–592, defined in `cosmolike/structs.c`: `like`, `cosmology`, `tomo`, `redshift`, `survey`, `pdeltaparams`, `nuisance`, `cmb`, `limits`, `Ntable`, `FPTbias`, `FPTIA`). Name the structure and field a function reads or sets (`like.Ncl`, `redshift.shear_nbin`), and who sets it. Fields worth a glossary entry go into `notes/glossary.md` (what the field holds, its units, the paper's symbol, and where it is set).
- **Caches:** many functions keep static tables recomputed when a cosmology or setting changes; say what triggers a recomputation, where the code shows it.
- **Headers (`.h`, `.hpp`):** a short page: what the header declares, which source file defines it, and only the inline code or class definitions it holds in detail.
- **pybind11 wrappers** (`*_wrapper*.cpp`, `interface.cpp`): what each exposes to Python, under which Python name, and what core function it calls or passes; group them in a table where many are alike.
- **Mathematics:** write the equations the code computes, in the papers' notation where the code follows it, naming each code variable's symbol. Inline mathematics must never touch a letter or digit (GitHub does not render it): $\mathrm{Mpc}/h$, $\mathrm{P^3M}$, never Mpc$/h$ or P$^3$M. No dollar sign except for mathematics.
- **Sections,** in this order: `## Explanation`; `## Not called on the paths documented here` (definitions nothing on those paths calls, each linked, with a few words on what is unused, checked with `grep`); `## Questions for the experts` (numbered, shown as "Questions for the developers"; a question the code answers keeps its place, followed by "**Answered (date):** …" and where); `## Tests to run` (numbered: a numerical choice or a hard-coded value is not asked about but worded as the test that would show whether it matters, what to vary, against what, and what would count as mattering); `## Bugs, by priority` only where the code shows one (`1. **(a)** …`, kinds (a) to (d), (a) for those that may give wrong results, each with its evidence and ending "**How to fix it:** …"); `## Known limitations, documented by the developers` where the code's comments or READMEs already describe a shortcoming (numbered, without a kind); then `###` notes on the definitions worth one. Questions and bugs keep their numbers once other pages cite them; after a renumbering, `scripts/bug_list.py --check` finds the stale citations in pycosmolike.
- **Settled by the pilot** (the pilot's pages are models: `notes/cosmolike/radial_weights.c.md` for a source file, `notes/cosmolike/structs.h.md` for the global structures, `notes/roman_real/interface/interface.cpp.md` for bindings, `notes/cosmolike/covariances/gaussian_cov.h.md` for a header):
  - Links inside a Markdown table escape the pipe: `[[cosmolike/x.c#f\|f]]`.
  - Every file on the site is linked, `roman_real/likelihood/_cosmolike_prototype_base.py` included; files outside it (yaml files, the data folder, CoCoA's own code) are named in backticks.
  - A pybind11 module gets one table per section (Python name | core function | what it sets or returns); overloads as "(scalar; vector)", linking `f` and `f (2)`.
  - Headers: what they declare, grouped, with links into the source file; `###` notes only for inline code and structs.
  - Fields as `struct.field` in backticks, naming the global variable (`cosmology.Omega_m`), not its typedef; say who sets them.
  - The developers' notes cited as "the developers' notes, `references/x.md`, "Section"" (or `SKILL.md`).
  - What a paper says about the code, unconfirmed by the code, is worded "the code's comment attributes …" or asked as a question.
  - No Flowchart section; no first person on the pages.
  - A paper outside the notation page (`notes/notation/papers.md`) is cited by author and year as the code's comment names it ("Fortuna et al. (2021)", with its arXiv ID or bibcode where the comment gives one), never by an abbreviation ("F21").
  - No Python module in the checkouts binds the cluster interfaces (the README puts them in a `des_cluster` project not mapped here): The question is asked once, in [[cosmolike/generic_interface_cluster.hpp]]; link it.
  - A question another page already asks is linked, not repeated ("see [[cosmolike/radial_weights.c]], question 3").
  - Long comments in the code are summed up, not restated; the page adds what they leave out.
  - A file excluded from the builds (its README or Makefile says so, or it no longer compiles): a short page saying so; its bugs, if listed, start "Matters only if the file is revived:".
  - Depth by weight: A header or a 20-line file gets a few lines; spend the effort on the files that compute.

## Reviewing a page

A review reads each page's notes against the code (claims checked with `grep` and short scripts against the code and `callgraph.json`; a source read whole only where the page depends on it throughout), in this order: (1) the bugs of kind (a), each verified independently against the lines and kept, downgraded, turned into a question, or removed, saying why; (2) what other pages say about this one (a claim another page contradicts, a mismatch between files); (3) the equations tied to papers (factors, signs, which variable is which symbol); (4) correctness against the code (callers and calls against `callgraph.json`), the connections between files, the mathematics, whether each question is real, clarity and English, and the format. Each finding states the problem and a proposed fix, then a line "Revised:" or "No change.", in `reviews/round<N>-<group>.md`, one `## <path>` section per page; the page is revised right after its findings.

## What a page may state

What the code, its comments, and the repositories' READMEs say (cited first where they say the same), what the developers' working notes add (the core's `.claude/skills/cosmolike-dev/`, cited by file name), and what follows from the code; the papers (Krause & Eifler 2017; Fang et al. 2020a, b) give the notation; anything else is a question for the developers. Every possible bug is a suspicion with its evidence; what the code's comments or the developers' working notes already state as a limitation goes under "## Known limitations, documented by the developers" (numbered, without a grade), not among the bugs. Every page keeps the notice that the site is unofficial.
