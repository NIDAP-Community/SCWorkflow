# Contributing to SCWorkflow

## Proposing changes with issues

If you want to make a change, it's a good idea to first
[open an issue](https://code-review.tidyverse.org/issues/)
and make sure someone from the team agrees that it’s needed.

If you've decided to work on an issue,
[assign yourself to the issue](https://docs.github.com/en/issues/tracking-your-work-with-issues/assigning-issues-and-pull-requests-to-other-github-users#assigning-an-individual-issue-or-pull-request)
so others will know you're working on it.

## Pull request process

We use [GitHub Flow](https://docs.github.com/en/get-started/using-github/github-flow)
as our collaboration process.
Follow the steps below for detailed instructions on contributing changes to
SCWorkflow.

![GitHub Flow diagram](https://raw.githubusercontent.com/CCBR/CCBR_NextflowTemplate/main/.github/img/GitHub-Flow_bg-white.png)


### Clone the repo

If you are a member of [NIDAP-Community](https://github.com/NIDAP-Community),
you can clone this repository to your computer or development environment.
Otherwise, you will first need to
[fork](https://docs.github.com/en/pull-requests/collaborating-with-pull-requests/working-with-forks/fork-a-repo)
the repo and clone your fork. You only need to do this step once.

```sh
git clone https://github.com/NIDAP-Community/SCWorkflow
```

> Cloning into 'SCWorkflow'... <br>
> remote: Enumerating objects: 1136, done. <br>
> remote: Counting objects: 100% (463/463), done. <br>
> remote: Compressing objects: 100% (357/357), done. <br>
> remote: Total 1136 (delta 149), reused 332 (delta 103), pack-reused 673 <br>
> Receiving objects: 100% (1136/1136), 11.01 MiB | 9.76 MiB/s, done. <br>
> Resolving deltas: 100% (530/530), done. <br>

```sh
cd SCWorkflow
```

### If this is your first time cloning the repo, install dependencies

- In an R console, install the R development dependencies with
  `devtools::install_dev_deps()`, and then make sure the package passes R CMD
  check by running `devtools::check()`. If R CMD check doesn't pass cleanly,
  it's a good idea to ask for help before continuing.

- Install [`pre-commit`](https://pre-commit.com/#install) if you don't already
  have it. Then from the repo's root directory, run

  ```sh
  pre-commit install
  ```

  This will install the repo's pre-commit hooks.
  You'll only need to do this step the first time you clone the repo.

### Create a branch

  Create a Git branch for your pull request (PR). Give the branch a descriptive
  name for the changes you will make, such as `iss-10` if it is for a specific
  issue.

  ```sh
  # create a new branch and switch to it
  git branch iss-10
  git switch iss-10
  ```

  > Switched to a new branch 'iss-10'

### Make your changes

Edit the code, write unit tests, and update the documentation as needed.

#### style

New code should follow the [tidyverse style guide](https://style.tidyverse.org).
You can use the [styler](https://CRAN.R-project.org/package=styler) package to
apply these styles, but please don't restyle code that has nothing to do with
your PR.

A brief overview of conventions according to the tidyverse style guide:

- most object names (variables and functions) should be in [snake_case](https://style.tidyverse.org/syntax.html#sec-objectnames)
- function names should use [verbs](https://style.tidyverse.org/functions.html#naming) where possible
- use `<-` for assignment
- use [pipes](https://style.tidyverse.org/pipes.html) to chain operations on a single object

Please see the [tidyverse style guide](https://style.tidyverse.org) for more details.

#### test

Most changes to the code will also need unit tests to demonstrate that the
changes work as intended.
Use [`testthat`](https://testthat.r-lib.org/) to create your unit tests and test
the code.
Test files are organized as described in
<https://style.tidyverse.org/tests.html>.
Take a look at the existing code in this package for examples.

To run the raw-data integration tests from the package root in a configured
R environment:

```r
devtools::test(filter = "Process_Raw_Data")
```

#### document

If you have written a new function or changed the API of an existing function,
you will need to update the function's documentation using
[roxygen2](https://cran.r-project.org/package=roxygen2) with
[Markdown syntax](https://roxygen2.r-lib.org/articles/rd-formatting.html).
See instructions on writing roxygen2 comments here:
<https://r-pkgs.org/man.html>.
If the function is used in a vignette, you may also need to update the vignette.

#### check

After making your changes, run `devtools::check()` from an R console to make
sure the package still passes R CMD check.

### Test fixtures

Test datasets are published as versioned data assets in the
[test-fixtures-v3 release](https://github.com/NIDAP-Community/SCWorkflow/releases/tag/test-fixtures-v3).
They are not tracked by Git or included in package source archives.
The bundle includes four frozen celldex reference datasets for offline
annotation tests. The Chariou raw files hold diverse T cell receptor data, 200
cells per sample, for the Raw Data tests.

Test fixtures are restored automatically when tests run. The first restore
requires internet access and the `piggyback` test dependency; verified local
fixtures can be reused offline. Do not add fixture files or archives to Git.

See the [advanced testing and CI guidance](copilot-instructions.md#test-fixture-releases)
for fixture releases, offline setup, local Podman resources, and maintenance
of pinned CI packages.

### Figure tests

Tests check a figure in two ways.

- **Data check.** The test compares the data behind the figure with a small
  saved file in `tests/testthat/_plot-data/`. These files are tracked in Git and
  the check runs everywhere, including CI. Use `expect_plot_data()`,
  `expect_composed_plot_data()`, `expect_plotly_plot_data()` or
  `expect_heatmap_plot_data()`, which are defined in
  `tests/testthat/helper-plot-data.R`.
- **Image check.** The test draws the figure and compares it with an image in
  `tests/testthat/_snaps/`. This lets you see a change to a figure by eye while
  you work. The images are not tracked in Git and CI skips these checks. Put
  `skip_on_ci()` after the data checks and any other expectations, then call
  `expect_plot_images()` at the end of the test so the skip hides nothing else.

To follow figure changes on your machine:

1. On a branch you trust, such as an up to date `DEV`, run the tests once. Each
   image is recorded as your baseline.
2. After you change code, run the tests again. A figure that changed fails the
   test and writes a file ending in `.new.png` next to its baseline.
3. Look at the difference with `testthat::snapshot_review()`. If the change is
   intended, keep it with `testthat::snapshot_accept()`.

Images reflect your own package versions, so a difference can come from a
different environment and not from your change. Delete the images in
`tests/testthat/_snaps/` to record new baselines.

#### Updating data baselines

When you change a figure on purpose, its data check fails until you replace the
saved file in `tests/testthat/_plot-data/`. To write the files instead of
comparing, run the tests with `SCWORKFLOW_UPDATE_BASELINES=true`. Then review the
changed files with `git diff --stat` and commit them.

Make the baselines in the CI image, because they depend on the package versions
there, and set the same math library settings that CI uses:

```
OPENBLAS_CORETYPE=Haswell
OPENBLAS_NUM_THREADS=1
OMP_NUM_THREADS=1
```

The tests that recompute a tSNE or UMAP need these settings. The math library
picks a different kernel on different CPUs, and a different number of threads
adds up numbers in a different order. The results differ by about 1e-14, and tSNE
amplifies that into a visibly different figure. Without the settings, a baseline
made on your machine can fail on CI, and so can a run with more threads. The CI
workflows and `.github/scripts/check-r-package-podman.sh` set them for you.

### Commit and push your changes

If you're not sure how often you should commit or what your commits should
consist of, we recommend following the "atomic commits" principle where each
commit contains one new feature, fix, or task.
Learn more about atomic commits here:
<https://www.freshconsulting.com/insights/blog/atomic-commits/>

First, add the files that you changed to the staging area:

```sh
git add path/to/changed/files/
```

Then make the commit.
Your commit message should follow the
[Conventional Commits](https://www.conventionalcommits.org/en/v1.0.0/)
specification.
Briefly, each commit should start with one of the approved types such as
`feat`, `fix`, `docs`, etc. followed by a description of the commit.
Take a look at the [Conventional Commits specification](https://www.conventionalcommits.org/en/v1.0.0/#summary)
for more detailed information about how to write commit messages.


```sh
git commit -m 'feat: create function for awesome feature'
```

pre-commit will enforce that your commit message and the code changes are
styled correctly and will attempt to make corrections if needed.

> Check for added large files..............................................Passed <br>
> Fix End of Files.........................................................Passed <br>
> Trim Trailing Whitespace.................................................Failed <br>
> - hook id: trailing-whitespace <br>
> - exit code: 1 <br>
> - files were modified by this hook <br>
> <br>
> Fixing path/to/changed/files/file.txt <br>
> <br>
> codespell................................................................Passed <br>
> style-files..........................................(no files to check)Skipped <br>
> readme-rmd-rendered..................................(no files to check)Skipped <br>
> use-tidy-description.................................(no files to check)Skipped <br>

In the example above, one of the hooks modified a file in the proposed commit,
so the pre-commit check failed. You can run `git diff` to see the changes that
pre-commit made and `git status` to see which files were modified. To proceed
with the commit, re-add the modified file(s) and re-run the commit command:

```sh
git add path/to/changed/files/file.txt
git commit -m 'feat: create function for awesome feature'
```

This time, all the hooks either passed or were skipped
(e.g. hooks that only run on R code will not run if no R files were
committed).
When the pre-commit check is successful, the usual commit success message
will appear after the pre-commit messages showing that the commit was created.

> Check for added large files..............................................Passed <br>
> Fix End of Files.........................................................Passed <br>
> Trim Trailing Whitespace.................................................Passed <br>
> codespell................................................................Passed <br>
> style-files..........................................(no files to check)Skipped <br>
> readme-rmd-rendered..................................(no files to check)Skipped <br>
> use-tidy-description.................................(no files to check)Skipped <br>
> Conventional Commit......................................................Passed <br>
> [iss-10 9ff256e] feat: create function for awesome feature <br>
> 1 file changed, 22 insertions(+), 3 deletions(-) <br>

Finally, push your changes to GitHub:

```sh
git push
```

If this is the first time you are pushing this branch, you may have to
explicitly set the upstream branch:

```sh
git push --set-upstream origin iss-10
```

> Enumerating objects: 7, done. <br>
> Counting objects: 100% (7/7), done. <br>
> Delta compression using up to 10 threads <br>
> Compressing objects: 100% (4/4), done. <br>
> Writing objects: 100% (4/4), 648 bytes | 648.00 KiB/s, done. <br>
> Total 4 (delta 3), reused 0 (delta 0), pack-reused 0 <br>
> remote: Resolving deltas: 100% (3/3), completed with 3 local objects. <br>
> remote: <br>
> remote: Create a pull request for 'iss-10' on GitHub by visiting: <br>
> remote: https://github.com/NIDAP-Community/SCWorkflow/pull/new/iss-10 <br>
> remote: <br>
> To https://github.com/NIDAP-Community/SCWorkflow <br>
> <br>
>   [new branch] iss-10 -> iss-10 <br>
>   branch 'iss-10' set up to track 'origin/iss-10'. <br>

We recommend pushing your commits often so they will be backed up on GitHub.
You can view the files in your branch on GitHub at
`https://github.com/NIDAP-Community/SCWorkflow/tree/<your-branch-name>`
(replace `<your-branch-name>` with the actual name of your branch).

### Create the PR

Once your branch is ready, create a PR on GitHub:
<https://github.com/NIDAP-Community/SCWorkflow/pull/new/>

Select the branch you just pushed:

![Create a new PR from your branch](https://raw.githubusercontent.com/CCBR/CCBR_NextflowTemplate/main/.github/img/new-PR.png)

Edit the PR title and description.
The title should briefly describe the change.
Follow the comments in the template to fill out the body of the PR, and
you can delete the comments (everything between `<!--` and `-->`) as you go.
When you're ready, click 'Create pull request' to open it.

![Open the PR after editing the title and description](https://raw.githubusercontent.com/CCBR/CCBR_NextflowTemplate/main/.github/img/create-PR.png)

Optionally, you can mark the PR as a draft if you're not yet ready for it to
be reviewed, then change it later when you're ready.

### Wait for a maintainer to review your PR

We will do our best to follow the tidyverse code review principles:
<https://code-review.tidyverse.org/>.
The reviewer may suggest that you make changes before accepting your PR in
order to improve the code quality or style.
If that's the case, continue to make changes in your branch and push them to
GitHub, and they will appear in the PR.

Once the PR is approved, the maintainer will merge it and the issue(s) the PR
links will close automatically.
Congratulations and thank you for your contribution!

### After your PR has been merged

After your PR has been merged, update your local clone of the repo by
switching to the main branch and pulling the latest changes:

```sh
git checkout main
git pull
```

It's a good idea to run `git pull` before creating a new branch so it will
start from the most recent commits in main.

## Helpful links for more information

- This contributing guide was adapted from the [tidyverse contributing guide](https://github.com/tidyverse/tidyverse/blob/main/.github/CONTRIBUTING.md)
- [GitHub Flow](https://docs.github.com/en/get-started/using-github/github-flow)
- [tidyverse style guide](https://style.tidyverse.org)
- [tidyverse code review principles](https://code-review.tidyverse.org)
- [reproducible examples](https://www.tidyverse.org/help/#reprex)
- [R packages book](https://r-pkgs.org/)
- packages:
  - [usethis](https://usethis.r-lib.org/)
  - [devtools](https://devtools.r-lib.org/)
  - [testthat](https://testthat.r-lib.org/)
  - [styler](https://styler.r-lib.org/)
  - [roxygen2](https://roxygen2.r-lib.org)
