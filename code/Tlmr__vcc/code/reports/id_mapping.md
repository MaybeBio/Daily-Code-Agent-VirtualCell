# Gene-ID mapping report — Stage 0

- [K562] duplicate symbol `TBCE`: ENSG `ENSG00000284770` dropped, kept `ENSG00000285053` (first occurrence)
- [K562] duplicate symbol `HSPA14`: ENSG `ENSG00000187522` dropped, kept `ENSG00000284024` (first occurrence)
- [K562] 565/8246 measured genes have no match in the challenge's 18,533-gene var_names (kept out of canonical matrix): LINC01409, LINC01128, MRPL20-AS1, MRPL20, RPL22, PIK3CD-AS2, AL450998.2, LINC00339, CDC42, RPL11, ELOA-AS1, HMGN2, RPS6KA1, SNHG3, SNHG12, PTP4A2, AK2, MRPS15, AL050341.2, C1orf50, KDM4A-AS1, RPS8, MRPL37, AL359504.2, LINC02609, RPL5, CCDC18-AS1, AC093157.1, SLC16A1-AS1, LINC00623 ...
- [K562] 238/10673 perturbations have an undefined `fold_expr` (target gene's own on-target readout, usually because it wasn't measurably expressed in controls) -> `kd_efficiency` set to 0.0 (lowest reliability weight), not left as NaN
- [K562] 1509/10673 perturbations target a gene not expressed in this line (`control_expr` < 0.05, 18 with unknown `control_expr` treated as not-silent) -- flagged as `target_silent`, kept in `Y_pert` as the Stage 1 noise-floor sample, not excluded
- [RPE1] duplicate symbol `HSPA14`: ENSG `ENSG00000187522` dropped, kept `ENSG00000284024` (first occurrence)
- [RPE1] 488/8748 measured genes have no match in the challenge's 18,533-gene var_names (kept out of canonical matrix): MRPL20-AS1, MRPL20, RPL22, CDC42, RPL11, HMGN2, SNHG3, SNHG12, PTP4A2, AK2, MRPS15, C1orf50, RPS8, MRPL37, AC092807.3, RPL5, CCDC18-AS1, MIR137HG, AC093157.1, SLC16A1-AS1, LINC02802, NBPF10, NOTCH2NLA, NBPF14, AC245297.3, HIST2H2AC, MRPS21, MRPL9, RPS27, TPM3 ...
- [RPE1] 61/2549 perturbations have an undefined `fold_expr` (target gene's own on-target readout, usually because it wasn't measurably expressed in controls) -> `kd_efficiency` set to 0.0 (lowest reliability weight), not left as NaN
- [RPE1] 217/2549 perturbations target a gene not expressed in this line (`control_expr` < 0.05, 5 with unknown `control_expr` treated as not-silent) -- flagged as `target_silent`, kept in `Y_pert` as the Stage 1 noise-floor sample, not excluded
