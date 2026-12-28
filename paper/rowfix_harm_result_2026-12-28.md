# Wrong names change the top genes, rowfix brings most of them back: PASS (one run, 2026-12-28)

Rules: `paper/rowfix_harm_rules_2026-12-28.md` (commit 7417566, before the run; code hash checked). Numbers: `output/rowfix_harm_2026-12-28.json`. Study numbers stay private until the labs answer.

| Comparison | Same top 100 genes as the truth: published names | repaired names | Correlation of differences: published | repaired |
|---|---|---|---|---|
| B | 0 | 83 | 0.00 | 0.99 |
| C1 | 0 | 90 | -0.01 | 0.98 |
| C2 | 1 | 85 | 0.00 | 0.98 |
| A (truth is another lab) | 1 | 31 | 0.00 | 0.76 |

The rules: B, C1, C2 needed at most 10 and at least 50. A needed -0.1 to 0.1 and at least 0.4. All hold.

Direction of the 500 top genes of the truth: right for 46% to 50% with published names (like a coin), 99% with repaired names.

**The mistake is silent.** With the published names a user still finds 639 to 4,371 genes with FDR under 5% in each comparison. Nothing warns the user, but the gene names are wrong.

**A simple warning sign.** Ten housekeeping genes are among the highest genes in nearly every cell. With published names their middle rank is 0.58 to 0.76 (1.0 is the highest), with repaired names 0.97 to 1.00. Anyone can check this in a minute. We did not test this check on correct tables, so we do not know how often it gives a false alarm.

## Limits
- The published half was nearly sure by logic. The repair is the real result.
- B, C1 and C2 come from one lab and one shared mistake. The truth is the lab's own file, so they can also be repaired without rowfix.
- rowfix was changed for table A before this run, so A is not a fresh table. Its truth is from another lab and another chip, which is why only 31 of 100 top genes agree. It has only 2 normal samples.
- rowfix names 83% to 89% of the rows. The other genes are missing from the repaired result.
- This is about a person who uses the public table. We did not look at the papers of these labs, and do not say that any paper is wrong.
- 3 studies are not a sign of how often this happens.
