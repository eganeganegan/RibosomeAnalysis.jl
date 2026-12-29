# Development and releases

## Everyday changes

Start from the latest `develop` and open a pull request back to `develop`.
Use `feat/` for features, `fix/` for bug fixes and `chore/` for maintenance.

```bash
git fetch origin
git switch --no-track -c fix/example origin/develop
```

Keep the development version in `Project.toml` for the whole cycle, for
example `0.5.0-DEV`. Record user-visible changes under Unreleased in
`CHANGELOG.md`. Include tests for changed behavior and update the usage
examples when the API changes.

Pull requests must pass tests on Julia 1.10 and the current stable Julia,
formatting and the documentation build. Merges into `develop` publish
[development documentation](https://eganeganegan.github.io/RibosomeAnalysis.jl/dev/).
Release tags supply the [stable documentation](https://eganeganegan.github.io/RibosomeAnalysis.jl/stable/).

## Release checklist

1. Create `release/x.y.z` from the latest `develop`. Reserve `main` for
   releases and urgent patches.
2. Set `Project.toml` to `x.y.z`. Date the changelog entry and update
   the version and release date in `CITATION.cff`.
3. Open a pull request against `main`. Confirm that the tests, controlled
   examples, formatting and documentation build pass.
4. Check both jobs in the public-data validation workflow. The first checks
   checksum-pinned public structures. The second checks trajectory formats,
   streaming and periodic distances against GROMACS. Investigate failures
   before merging. See [Validation](validation.md) for the scope of the checks.
5. Merge into `main`. Comment `@JuliaRegistrator register` on the release
   commit and follow the registration in Julia General.
6. Verify that TagBot created the expected tag and GitHub release. Check
   the stable documentation and archival DOI. If the tag did not trigger
   a documentation build, run the documentation workflow on the tag.
7. Open a pull request to bring the release changes back into `develop`.
   Set the next development version and start a new Unreleased section.

## Urgent patches

Check that `main` matches the latest release tag before creating
`hotfix/x.y.z` from it. Use the next patch version, follow the release
checklist and bring the fix back to `develop` while retaining its planned
development version.

The public-data workflow also runs weekly on the default branch. To check
a development commit before a release, select `develop` in the workflow's
manual run menu or run the following command.

```bash
gh workflow run public-validation.yml --ref develop
```
