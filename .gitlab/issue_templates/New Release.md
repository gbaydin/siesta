<!-- THIS TEMPLATE IS FOR MAINTAINERS ONLY -->

List of software and documentation tasks required to release Siesta (version):

1. [ ] Ensure copyright year in `Docs/Contributors.txt` is up to date.

2. [ ] Check test outputs and update them if needed.

----

3. [ ] Run `release.sh` script to create manuals, tarball for distribution, checksums and signatures.

4. [ ] Check that everything is OK with those assets:
    - [ ] Code compiles.
    - [ ] Code runs correctly.
    - [ ] Manuals look OK.
    - [ ] Checksums are correct.
    - [ ] Signatures are valid.

----

5. [ ] Tag the release commit (with leading `v` for versions `4.*` and lower, without `v` if not).

6. [ ] Create a page on the GitLab wiki with the Release notes for this version.

7. [ ] Update the [Guide to Siesta versions](https://gitlab.com/siesta-project/siesta/-/wikis/Guide-to-Siesta-versions) on GitLab.
       Check that the new Release Notes wiki page is linked from it.

8. [ ] Run `release.py` script to create GitLab release.
       GitLab will automatically send an email notification of the release to users that track the repository.

9. [ ] Update the [Guide to Siesta versions](https://gitlab.com/siesta-project/siesta/-/wikis/Guide-to-Siesta-versions) on GitLab
        by adding a link to the GitLab release that was just created.

----

10. [ ] Bump `version.info` to post-release value (if it is still in use).

11. [ ] Use `towncrier` to build the documentation, go to top-level dir, run `towncrier`

12. [ ] Tag the first post-release commit in order to enable correct version descriptors.

13. [ ] Create new milestone for next release to enable tracking issues and merge requests.
