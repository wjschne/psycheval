# psycheval

R package of psychometric functions for individual psychological
evaluations (standard scores, composites, difference scores, conditional
distributions, W scores, and stability). It accompanies the *Individual
Psychometrics* online textbook.

## Conventions

Read `dev/CONVENTIONS.md` before adding or changing a function. It lists
the rules psycheval follows (arguments, return values, S7 classes,
documentation, tests, code, NEWS) and a checklist for new functions.

- Follow those rules. Refer to them by ID (e.g., ARG-2) in commit
  messages when relevant.
- When a decision sets or changes a convention, update
  `dev/CONVENTIONS.md` in the same commit.
- If a request conflicts with a rule, point out the rule and ask before
  breaking it.
- Departures found in existing code go in the “Open inconsistencies”
  table rather than being fixed silently.

## Other project files

- `dev/priorities.md`: roadmap, release checklist, and backlog.
- `NEWS.md`: add an entry under the development version for every
  user-visible change.

## Working in this repository

- Edit roxygen comments in `R/`, then run `devtools::document()`. Do not
  edit `NAMESPACE` or `man/` by hand.
- Edit `README.Rmd`, not `README.md`, then re-knit with
  `devtools::build_readme()`. The pre-commit hook refuses commits when
  `README.md` is older than `README.Rmd`; do not bypass it with
  `--no-verify`.
- Register S7 methods for base generics (such as `print`) inside
  [`local()`](https://rdrr.io/r/base/eval.html), and qualify functions
  in S7 property getters with `pkg::` (S7-2, S7-4).
- Do not change the default coefficients of
  [`estimated_stability()`](https://wjschne.github.io/psycheval/reference/estimated_stability.md)
  without checking them against Table 3 of Breit et al. (2024).
