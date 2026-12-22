# Run the Composite IQ shiny app

Downloads and runs the Composite IQ shiny app from GitHub
(<https://github.com/wjschne/compositeiq>) via
[`shiny::runGitHub()`](https://rdrr.io/pkg/shiny/man/runUrl.html). An
internet connection is required.

## Usage

``` r
composite_iq_shiny(launch.browser = TRUE)
```

## Arguments

- launch.browser:

  run shiny app in default browser

## Value

Called for its side effect of running the shiny app. Returns `NULL`
invisibly if the required packages are not available.

## Details

The app needs the following packages: `shiny`, `bsicons`, `reactable`,
`shinyjs`, `dplyr`, `stringr`, `tibble`, `readr`, `bslib`, `scales`,
`brand.yml`, `lubridate`, `htmltools`, `purrr`, `shinyvalidate`,
`tidyr`, `fresh`, `unusualprofile`, `ggplot2`, `ggtext`,
`distributional`, `ggdist`, `writexl`, `readxl`, `ggnormalviolin`, and
`ragg`. If any are missing, the user is asked for permission before they
are installed.

## Examples

``` r
if (interactive()) {
  composite_iq_shiny()
}
```
