# Contributing

How the four of us work in this repository. The rules for code and data are in `CLAUDE.md` under "Rules". This page is the workflow around them.

## Setup

```bash
make venv
```

This creates `.venv` with the pinned packages of `requirements-lock.txt` and with ruff. Without `make`, use the commands of the README and add `-r requirements-dev.txt` to the install.

Optional: `pre-commit` runs the checks before every commit. Install it outside the project venv (`pipx install pre-commit` or `brew install pre-commit`), then run `make hooks` once in your clone.

## Branches and pull requests

- One branch per milestone, per group of milestones or per fix, started from `main`: `milestone-6-statistics`, `fix-land-filter`. No commits directly on `main`.
- Open a pull request and fill in the template. Ask one other member to review it.
- As for commits, the description carries no co-author line and no footer of a tool.
- Merge when the checks on GitHub are green and the review is done.
- A pull request may hold several milestones when they build on each other, as the analysis of Milestones 6 to 10 does: `milestones-6-10-analysis`. It then has one commit per topic, in the order of the milestones, so that it can be reviewed commit by commit.

## Commits

- One line that says what the commit does, as a sentence in the imperative: "Add the direction filter", "Fix the land check at 120 E".
- The author's name only, without a co-author line.
- One topic per commit, so that it can be reverted or cherry-picked alone.

## Before you push

```bash
make check
```

This runs ruff and the tests, the same commands as on GitHub.

- The tests need no downloaded data. The few tests marked `data` read `data/processed/masks.nc` and are skipped where the file is missing.
- New code gets a test with a known answer: a place on the map, a planted link, a hand-made table.
- Every method is explained in its docstring: what it computes and why. Each of us has to explain every method to the instructors.

## Pipeline and results

- The steps run from the repository root, in order: `make pipeline` runs steps 02 to 06, and `make events`, `make links` and `make network` run single steps. `make analysis` runs the analysis steps from 07 on, with the checks 11b and 11c and the extensions that need no further download. `make extras` runs the rest: step 06b, which takes about an hour, and the steps that need the southern buoys (`01c`) or the swell partitions (`01b`). Together they rebuild every number of the report except those of the optional check 05b. Run times and memory are in the README.
- When the code of a step changes, or the code that it imports from `src/`, rerun this step and every step after it (events, links, network). Commit the changed files in `results/` in the same pull request. After a rerun of steps 04 to 06, also rewrite the manifest of the derived files with `python pipeline/check_derived.py --write` and commit it. `make derived-check` tells whether your local files are those of the manifest.
- Numbers in `README.md`, `CLAUDE.md`, `docs/` and `report/main.tex` are copied from the files in `results/`.
- A new dependency goes into `requirements.txt`. Install it and run `make lock` to refresh `requirements-lock.txt`.

## Never

- Never commit data: `data/` is ignored by Git and stays that way.
- Never start a Copernicus download in parallel or restart one without asking the group. Copernicus rejects parallel requests and can disable the account. There is no `make` target for the download for this reason.
- Never change `feasibility/`. It is frozen.
