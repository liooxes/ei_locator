# Identify locations for additional nodes in ecological infrastructure

[![made-with-r](https://img.shields.io/badge/Made%20with-R-1f425f.svg)](https://www.r-project.org/) [![GPL-2 license](https://img.shields.io/badge/License-GPL--2-blue.svg)](https://www.gnu.org/licenses/old-licenses/gpl-2.0.html)

## About the Project

This repository contains the codebase used to identify and prioritize locations for additional nodes in ecological infrastructure.

## Requirements

The usage of this codebase requires [R](https://cran.r-project.org/mirrors.html) (\>4.5.2) and [R Studio](https://posit.co/downloads) (\>2026.01.0).

Additionally, before using the script files make sure to provide a set of focal points and a cost surface.

### Built with

-   [terra](https://rspatial.github.io/terra/index.html): 1.8-86
-   [igraph](https://r.igraph.org/): 2.2.2
-   [Matrix](https://matrix.r-forge.r-project.org/): 1.7-4

### Using also

-   [styler](https://styler.r-lib.org/): 1.11.0
-   [lintr](https://lintr.r-lib.org/): 3.3.0-1

## Structure

| File/Folder | Content |
|----|----|
| `main.R` | actual working version of the whole processing pipeline |
| `R/` | subfolder with functions that are stacked together in `main.r` |
| `test/` | tests **(not implemented, so far)** |
| `benchmarks/` | benchmark pipelines to test methods and their behavior |

## Roadmap

-   [ ] Refactoring
    -   [ ] further divide function to files and update their names
    -   [ ] define wrappers
        -   [ ] file writers
        -   [ ] iterators
    -   [ ] setup style and lint action (GitHub)
-   [ ] Development
    -   [ ] adopt to polygon type (based on AV or resistance map)
    -   [ ] reduce number of candidate nodes (based on observation, that resistance does not change much on same resistance stratum)
    -   [ ] implement and check final scoring for points!
-   [ ] Testing
    -   [ ] write tests for all functions, start with datatypes and behavior
    -   [ ] add edge cases, id and crs checking
    -   [ ] setup test action (GitHub)
-   [ ] Optimization
    -   [ ] mean effective resistance (bottleneck)
    -   [ ] candidate edges resistances (bottleneck)
-   [ ] Community standard
    -   [x] Code of conduct
    -   [x] Branch protection (for main)
    -   [x] Licence
    -   [ ] Contributing
    -   [ ] Security
-   [ ] Other
