# Editorial workflow

1. Collect the author's notes and identify the intended argument, audience and language.
2. Research claims where necessary. Record sources, dates and the difference between observed data and forecasts.
3. Draft the article using the local style and voice files. Prefer concrete examples already supported by the notes.
4. Review the whole draft with Humanizer, then apply local rules. Compare the revised claims against the original and restore any missing qualifications.
5. Produce the other language version. Verify equivalent claims, source links, image paths and metadata.
6. Run npm run lint:writing (all articles) or node scripts/lint-writing.mjs src/content/blog/example.md (selected articles). Resolve genuine problems; document intentional exceptions in review.
7. Run npm run build and review rendered content. Obtain author approval when required before publishing.

The GitHub Actions editorial workflow reports warnings for changed articles. It does not call an AI API, modify articles, or block publication for subjective style findings. The Humanizer skill is invoked by a compatible agent, not by the lint script.

## Upstream

Humanizer v4.0.0, https://github.com/blader/humanizer, MIT license. Vendored as an exact copy of SKILL.md (Git blob bc51a89764e96c0178c707a2a7158d8dca4e6920) and LICENSE in both agent skill directories. Review upstream changes before updating both copies.
