# GLASS exome feasibility decision

Hold scoring. [Metadata audit](../output/trackA_glass_exome_2026-12-26.json) uses the [same input order and sources](trackA_glass_clinical_2026-12-26.md). No molecular outcomes. Preserve the [original rule](trackA_a23_prereg_R_2026-12-12.md).

- Among 89 non-TCGA primary GBM exome candidates, 83 have surgery number one and 71 also have grade IV and wild-type IDH recorded. This last filter is a descriptive sensitivity check only. Prior treatment and cohort independence are unverified. Removing the largest source code leaves 47 in this subset, below the historical 50. Source codes need not denote sites.
- Only one GBM case appears across both platforms. Case overlap cannot establish matched tissue. Even hypothetical perfect agreement in one representative independent pair leaves a one-sided exact 95% upper discordance limit of 95%. For illustration, 29 such pairs without disagreement would bound overall discordance below 10%. Neither figure measures accuracy or sets a new gate. Class-specific errors need separate evidence.
- The [GLASS release](https://www.synapse.org/Synapse:syn17038081) describes kallisto TPM. [Varn et al., RNA sequencing methods](https://www.barthel-lab.com/publications/data/2022_Cell_GLASSx.pdf) describe kallisto on Ensembl 75 and STAR for strand assessment. The published matrix cannot directly supply the frozen GDC STAR count and TPM inputs. Current annotation equivalence is unverified.

## Conditions to reopen the same question

Require an independent series with matched tissue, capture design, masked exome calls and a validated whole-gene reference. Check callability across the entire gene, including boundaries, segmentation gaps, purity, ploidy and subclonal uncertainty. Exon loss alone cannot establish uninterrupted whole-gene loss. Require blinded adjudication of partial calls. Predefine class-specific agreement and uncertainty requirements before opening any labels. Do not select a caller using GLASS outcomes.

Separately require documented compatible RNA quantification or a prospectively validated cross-platform procedure on independent specimens. Preserve GLASS for a future locked evaluation only after these conditions and clinical exclusions are resolved. No test was spent. No further GLASS assay exports needed now.
