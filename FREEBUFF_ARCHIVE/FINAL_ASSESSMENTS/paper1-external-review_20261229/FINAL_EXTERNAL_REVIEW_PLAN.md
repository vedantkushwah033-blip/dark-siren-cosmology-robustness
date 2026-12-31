# Final External Review Plan

Date: 2026-12-29.

## Objective

Obtain at least two independent expert assessments of the manuscript before journal submission.

## Steps

1. **Verify candidate details** (authors' responsibility): Confirm current affiliations and email addresses for the five candidates in `EXPERT_REVIEWER_SHORTLIST.md`.

2. **Send invitations**: Use the drafts in `EXTERNAL_REVIEW_INVITATIONS.md`. Target: send to all five to secure at least two acceptances. Attach the manuscript PDF, supplementary material, and reproducibility package on request only.

3. **Track responses**: Update `REVIEWER_CONTACT_STATUS.md` as invitations are sent and responses received.

4. **Conduct reviews**: Provide reviewers with `REVIEWER_EVALUATION_TEMPLATE.md` and the full package. Allow 2-4 weeks.

5. **Address feedback**: Revise manuscript based on reviewer comments. Document all changes.

6. **Re-audit**: Run `FINAL_PUBLICATION_READINESS_AUDIT.md` checklist again after revisions.

7. **Submit**: Submit to MNRAS (primary) or Astronomy and Computing (alternative) per `JOURNAL_SELECTION_AND_SUBMISSION_PACKAGE.md`.

## Cluster analysis decision

The existing five-size analysis has one specific unresolved weakness: all tests use one-stage SRS with equal clusters and constant influence within clusters. No additional experiments were run because they would not address this weakness — the weakness is design coverage, not the number of cluster sizes. Additional experiments should only be conducted if they use unbalanced, unequal-probability, or spatially correlated designs, which requires new simulation code.

## Current status

- Invitations: drafted (5), not sent.
- Reviews: 0 received.
- Verdict remains: B — READY AFTER EXTERNAL REVIEW.