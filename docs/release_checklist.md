# Release checklist

[Data statement](data_statement.md) · [Manuscript](../manuscript/manuscript.md) · [TRIPOD+AI checklist](../manuscript/tripod_ai_checklist.md) · [Review packet](review_checklist.md)

The repository is private. This checklist lists what must be true before it, or the manuscript, goes public. Automated items are enforced by `make release-check`. Everything else is a decision or an action for the project owner. No item here has been actioned on the owner's behalf.

## 1. Automated gate

Run `make release-check` for the privacy rules, which every push also runs. Run `.venv/bin/python -I scripts/check_release.py --release` to make open owner decisions fail too.

- [x] No raw downloads, caches, environments or real-data ledgers are tracked. `runs/step8/source.json` is never committed.
- [x] Every tracked file under `runs/` is on the synthetic allowlist.
- [x] No local home-directory paths, email addresses, GEO sample identifiers or credential-like strings appear in tracked text files.
- [x] No tracked file exceeds 50 MB.
- [x] `CITATION.cff`, the [data statement](data_statement.md) and this checklist exist.
- [x] `make claims` ties 47 numbers in the README, summary, status page and manuscript to their sources.

## 2. Owner decisions

- [ ] **License.** No LICENSE file exists, so by default others have no permission to reuse the code. Common choices are MIT or Apache-2.0 for code, and CC BY 4.0 for documents and figures. Apache-2.0 adds an explicit patent grant. Whatever you choose, keep the MSigDB attribution in the [data statement](data_statement.md#attribution), which CC BY 4.0 requires.
- [ ] **Authors.** Replace the placeholders in [CITATION.cff](../CITATION.cff) and the [manuscript](../manuscript/manuscript.md). Decide whether to add ORCID identifiers.
- [ ] **Ethics determination.** Record your institution's determination for secondary analysis of public, de-identified data. Add it to the manuscript's Methods 2.10.
- [ ] **GEO terms.** Read the [GEO disclaimer](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html) for the intended use. An automated reader could not open it.
- [ ] **Visibility.** Decide whether and when to make the GitHub repository public. Changing visibility publishes the full git history, so run the automated gate on the commit you intend to publish.
- [ ] **Archive.** If public, create a tagged release and archive it, for example on Zenodo, to obtain a DOI. Add that DOI to the manuscript's code availability statement and to `CITATION.cff`.

## 3. Before submitting the manuscript

- [ ] Close the gaps listed in the [TRIPOD+AI checklist](../manuscript/tripod_ai_checklist.md#gaps-to-close-before-submission). These include a baseline characteristics table from published aggregate tables, funding, competing interests, contributions and patient and public involvement.
- [ ] Confirm the follow-up time origin with the GSE26549 custodians, or keep reporting it as unresolved.
- [ ] Complete at least the independent statistical review in the [review packet](review_checklist.md).
- [ ] Check the target journal's policy on AI-assisted writing, and adjust the manuscript's declaration to match.
- [ ] Rerun `make claims` after any edit to a reported number.

## 4. What a release must not imply

A public repository makes no clinical claim. The README, model card and manuscript all state that the work is a research prototype with inconclusive results and no external validation. Keep that framing in any announcement, abstract or website.
