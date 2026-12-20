# Release checklist

[Data statement](data_statement.md) · [Manuscript](../manuscript/manuscript.md) · [TRIPOD+AI checklist](../manuscript/tripod_ai_checklist.md) · [Review packet](review_checklist.md)

This checklist lists what must be true before the repository goes public. Automated items are enforced by `make release-check`. Everything else is a decision or an action for the project owner. No item here has been actioned on the owner's behalf.

## 1. Automated gate

Run `make release-check` for the privacy rules, which every push also runs. Run `.venv/bin/python -I scripts/check_release.py --release` to make open owner decisions fail too.

- [x] No raw downloads, caches, environments or real-data ledgers are tracked. `runs/ordering/source.json` is never committed.
- [x] Every tracked file under `runs/` is on the synthetic allowlist.
- [x] No local home-directory paths, email addresses, GEO sample identifiers or credential-like strings appear in tracked text files.
- [x] No tracked file exceeds 50 MB.
- [x] `LICENSE`, `CITATION.cff`, the [data statement](data_statement.md) and this checklist exist.
- [x] `make claims` ties the headline numbers in the README, summary, status page and write-up to their sources.

## 2. Owner decisions

The project is published as an open-source AI model project, not as a paper.

- [x] **License.** MIT, in [LICENSE](../LICENSE). The MSigDB attribution in the [data statement](data_statement.md#attribution) is kept, as CC BY 4.0 requires.
- [x] **Author.** Nipun Saxena, in [CITATION.cff](../CITATION.cff).
- [x] **Commit identity.** Commits use the GitHub no-reply address, so no personal email appears in the public history.
- [x] **Ethics.** Not sought. The project uses only public, de-identified data and collects nothing from anyone.
- [ ] **GEO terms.** Optional: read the [GEO disclaimer](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html) once. An automated reader could not open it.
- [ ] **Visibility.** Make the repository public on GitHub, after `make release-check` passes on the commit you publish.

## 3. If the write-up is ever submitted

The [technical write-up](../manuscript/manuscript.md) is kept as a draft and is not being submitted. Submitting it would first need the items in its [TRIPOD+AI checklist](../manuscript/tripod_ai_checklist.md#gaps-to-close-before-submission), including an ethics statement acceptable to the journal.

## 4. What a release must not imply

A public repository makes no clinical claim. The README, model card and manuscript all state that the work is a research prototype with inconclusive results and no external validation. Keep that framing in any announcement, abstract or website.
