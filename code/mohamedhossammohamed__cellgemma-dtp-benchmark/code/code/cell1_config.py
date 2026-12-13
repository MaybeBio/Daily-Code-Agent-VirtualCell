# === CELL 1: SINGLE CONTROL PANEL (CONFIG) ===
CONFIG = {
    "MODE": "STAGE1",          # Options: "CALIBRATE", "CALIBRATE_V2", "STAGE1", "STAGE2"
    "BATCH_SIZE": 4,           # Auto-halves to 2 then 1 if CUDA OOM occurs
    "MAX_NEW_TOKENS": 2048,    # Must stay IDENTICAL within a stage (2048 for STAGE1 on L4; 4096 for STAGE2)
    "TEMPERATURE": 0.7,        # Never set do_sample=False (greedy causes +-only collapse)
    "STAGE1_CELLS": [0, 1],
    "STAGE1_SEEDS": [42],
    "STAGE2_CELLS": [0, 1, 2],
    "STAGE2_SEEDS": [42, 137, 2026],
    "STAGE2_COMPOUNDS": [],    # Populated after PM audits STAGE1 REPORT.md
    "OUT_DIR": "/content/dtp_experiment",
    "MOUNT_DRIVE": False,      # Set True if we want persistent Google Drive backups
}

# Exact 20-compound panel: (Compound, Arm, PubChem CID, Doses in uM)
COMPOUND_PANEL = [
    # Cross-Field (12, all 5.0 uM; Niclosamide also 0.5 uM)
    ("Atovaquone", "Cross-Field", 74989, [5.0]),
    ("Tafenoquine", "Cross-Field", 115358, [5.0]),
    ("Niclosamide", "Cross-Field", 4477, [5.0, 0.5]),
    ("Pyrimethamine", "Cross-Field", 4993, [5.0]),
    ("Doxycycline", "Cross-Field", 54671203, [5.0]),
    ("Linezolid", "Cross-Field", 441401, [5.0]),
    ("Ciclopirox", "Cross-Field", 2749, [5.0]),
    ("Disulfiram", "Cross-Field", 3117, [5.0]),
    ("Trazodone", "Cross-Field", 5533, [5.0]),
    ("Trimetazidine", "Cross-Field", 21109, [5.0]),
    ("Fluvastatin", "Cross-Field", 446155, [5.0]),
    ("Sertraline", "Cross-Field", 68617, [5.0]),
    # Positive Controls (4, both 5.0 uM and 0.5 uM except Etomoxir 5.0 uM only)
    ("RSL3", "Positive Control", 1750826, [5.0, 0.5]),
    ("Vorinostat", "Positive Control", 5311, [5.0, 0.5]),
    ("(+)-JQ1", "Positive Control", 46907787, [5.0, 0.5]),
    ("Etomoxir", "Positive Control", 9840324, [5.0]),
    ("Belinostat", "Positive Control", 6918638, [5.0, 0.5]),
    # Negative Controls (2, 5.0 uM)
    ("Acetaminophen", "Negative Control", 1983, [5.0]),
    ("Aspirin", "Negative Control", 2244, [5.0]),
    # Directional Controls (2, both 5.0 uM and 0.5 uM)
    ("Osimertinib", "Directional Control", 71496458, [5.0, 0.5]),
    ("Trametinib", "Directional Control", 11707110, [5.0, 0.5]),
]

# 22-gene HGNC scorecard
MOD_A = ["GPX4", "SLC7A11", "AIFM2", "KDM5B", "AXL", "YAP1", "CPT1A", "NFE2L2"]
MOD_B = ["ACSL4", "LPCAT3", "TFRC", "PTGS2", "TXNIP", "MYC"]
MOD_B_NO_MYC = ["ACSL4", "LPCAT3", "TFRC", "PTGS2", "TXNIP"]
MOD_C_STRESS = ["DDIT3", "HSPA5", "ATF3", "GDF15", "HSP90AA1"]
MOD_C_RIBO = ["RPLP0", "RPS6"]
SCORECARD_GENES = MOD_A + MOD_B + MOD_C_STRESS + MOD_C_RIBO
