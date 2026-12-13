# Release and DOI instructions
1. Confirm creator metadata, copyright, institutional/funder requirements and the proposed MIT license. If changing the license, update LICENSE, CITATION.cff and .zenodo.json consistently. No ORCID or DOI has been guessed.
2. Create a public repository called `orientation-certified-classification` at https://github.com/new. Extract the ZIP, then upload the contents of the extracted repository folder, including dotfiles, and commit them. Do not upload just the ZIP.
3. Log in to https://zenodo.org/ with GitHub, authorize the integration and enable the repository at https://zenodo.org/account/settings/github/ before publishing the release.
4. Create a GitHub release on the reviewed commit, tag `v1.0.0`, title `Reproducibility release v1.0.0`.
5. Verify the archived Zenodo record, files and metadata. Copy the version-specific DOI once assigned. Do not describe the deposit as published until confirmed.

Official documentation: https://help.zenodo.org/docs/vcs/enable-repository/ and https://help.zenodo.org/docs/vcs/archive-software/vcs-upload/.

If the integration cannot be used, upload the release manually as a software record in Zenodo instead; use one route to avoid duplicate deposits.

Suggested manuscript statement only after deposit: The computational implementation, benchmark definitions, interval certificates and numerical results are available in the GitHub repository [repository URL] and archived in Zenodo at [version-specific DOI].
