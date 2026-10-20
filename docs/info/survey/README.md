# Raw survey notes

Unedited inventories produced on 2026-10-20 by AI agents surveying the
NCrystal code (branch `tk_volatile`), the papers in `nocheck/papers`, the
GitHub wiki, the notebooks repository and the publication record. They are
the raw source notes behind the chapters in `docs/info/`, kept for reference
while those are written. They are not reviewed, may contain mistakes, and
are meant to be removed from the history before anything is merged into
`develop` (they are in a single commit of their own for that reason).
Since they were written, the `sablegacy` component and the 2.0.0-4.4.6
inelastic algorithms (the legacy `vdoslux` values and `knllux=-1`) have
been removed; the notes still describe them.

| File | Covers |
|---|---|
| `code_inelastic_dynamics.md` | vdos, sab, sabscatter, sablegacy, phys_utils, freegas, gasmix, dyninfoutils, stdscatfactory (inelastic side), cfg vars, tests |
| `code_elastic_crystallography.md` | powderbragg, scbragg, lcbragg, elincscatter, FillHKL, sgsym, infobld, lazlau, filter tables, cfg vars, tests |
| `code_other_tooling.md` | absorption, SANS, atom database, multiphase/density/temperature, NCMAT format by version, quick factories, plugins, Python tooling, MiniMC, data library, integrations |
| `papers_core.md` | CPC 2020 framework paper, JCP 2019 sampling paper, URANOS preprint (not an NCrystal paper), Davis 1993 multinomial (irrelevant), Seeger 2002 mosaic algorithm, Willendrup 2006 PowderN |
| `papers_elastic_extinction.md` | CPC 2021 elastic paper, Kittelmann 2026 Becker-Coppens revisit, Xu 2025 Be extinction, Dollase 1986, Sabine 1985/1988 |
| `wiki_notebooks_publications.md` | wiki pages, notebooks, website, publication list |
