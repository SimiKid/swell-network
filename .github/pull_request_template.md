## What changes

<!-- Two or three sentences: what this pull request does and why. Name the milestone of docs/PLAN.md. -->

## How it was checked

<!-- Which pipeline steps you ran, on which data, and what you looked at in the results. -->

## Checklist

- [ ] `make check` passes (ruff and pytest), and new code has a test with a known answer.
- [ ] Every new or changed method is explained in its docstring: what it computes and why.
- [ ] If results changed: the affected steps were rerun, the files in `results/` are committed, and the numbers in `README.md`, `CLAUDE.md`, `docs/` and `report/main.tex` come from them.
- [ ] No data, no credentials, no absolute paths. New dependencies are in `requirements.txt` and `requirements-lock.txt`.
- [ ] Random seeds are fixed, and `feasibility/` is unchanged.
