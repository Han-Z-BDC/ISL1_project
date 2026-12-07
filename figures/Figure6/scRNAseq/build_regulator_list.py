"""Regulator gene list for the 7.4k competency programs (user, 2026-12-02: "focus on TFs and transcriptional regulators
such as LMO4"; "include cofactors like LMO4 too, and known epigenetic modifiers, such as genes in the PRC2 complex,
SWI/SNF complex and so on").
Sources (study_config/annotation/):
  TF_names_v_1.01.txt                      Lambert et al. 2018, Cell 172:650, human TFs (1,639)
  AnimalTFDB4_Homo_sapiens_Cof.txt         AnimalTFDB 4 human transcription cofactors (1,024; downloaded by the user
                                           from guolab.wchscu.cn/AnimalTFDB4, 2026-12-02)
  EpiFactors_v2.0_EpiGenes_main.csv        EpiFactors v2.0 (Marakulina et al. 2023, NAR), epifactors.autosome.org
                                           public_data/v2.0/EpiGenes_main.csv, downloaded 2026-12-02
Added by hand (user, 2026-12-02: "Add LMO3 and LMO4"): LMO3, LMO4 as cofactors (family LIM, as LMO1 / LMO2), missing
  from AnimalTFDB 4.
Tighter list (option B, user, 2026-12-02: "go with B and add ERBB4"; "just the current ones + ERBB4"; the broad lists
  brought in kinases, transporters and adhesion genes such as RPS6KA3, SLC26A3, TENM2):
  EpiFactors   kept only with a core chromatin function (EPI_CORE: histone modification write / read / erase, chromatin
               remodeling, Polycomb, histone chaperone, DNA modification, scaffold); genes listed only as "... cofactor",
               RNA modification, TF or protein modification are left out
  AnimalTFDB   every family except DROP_FAMILIES (the "Others" catch-all and non-transcriptional families)
  ERBB4        added by hand (class cofactor; nuclear 4ICD acts as a transcriptional coregulator)
One class per gene, in the order TF > epigenetic > cofactor (user, 2026-12-02); the membership columns keep every source
(epifactors / cofactor_animaltfdb = in the source list, before the B filter).
Writes study_config/annotation/regulators.tsv (reruns overwrite): gene, class, tf_lambert, epifactors, cofactor_animaltfdb,
  cofactor_family, epi_function, epi_complex, note
Run (Mac or Alpine, light): python ../figures/Figure6/scRNAseq/build_regulator_list.py   (from scRNAseq/)
"""
import re
from pathlib import Path

import pandas as pd

A = Path("study_config/annotation")
tf = set(pd.read_csv(A / "TF_names_v_1.01.txt", header=None, keep_default_na=False)[0])
cof = pd.read_csv(A / "AnimalTFDB4_Homo_sapiens_Cof.txt", sep="\t", keep_default_na=False)[["Symbol", "Family"]]
added = pd.DataFrame({"Symbol": ["LMO3", "LMO4"], "Family": ["LIM", "LIM"]})
assert not added.Symbol.isin(cof.Symbol).any()
cof = pd.concat([cof, added], ignore_index=True).drop_duplicates("Symbol")
epi = pd.read_csv(A / "EpiFactors_v2.0_EpiGenes_main.csv", keep_default_na=False)
epi = epi.groupby("HGNC_symbol", sort=False).agg(epi_function=("Function", lambda x: "; ".join(dict.fromkeys(x))),
                                                  epi_complex=("Complex_name", lambda x: "; ".join(dict.fromkeys(x)))).reset_index()
epi["epi_complex"] = epi.epi_complex.replace("#", "")

EPI_CORE = {"Histone modification write", "Histone modification writer", "Histone modification read",
            "Histone modification erase", "Histone modification", "Chromatin remodeling", "Polycomb group (PcG) protein",
            "Histone chaperone", "DNA modification", "Scaffold protein"}
DROP_FAMILIES = {"Others", "SLC", "CAMK", "FGF", "Heat shock protein", "Coiled-coil", "Ankyrin repeat", "PARP", "MAGE", "FAM",
                 "CENP", "RNA binding protein", "HNRNP", "Nucleoplasmin", "Casein", "Actin", "Cyclin", "Erbb2"}
HAND = {"ERBB4": "cofactor added by hand (nuclear 4ICD acts as a transcriptional coregulator)"}
epi["core"] = epi.epi_function.map(lambda f: any(t.strip() in EPI_CORE for t in re.split("[,;]", f)))
epi_core = set(epi.HGNC_symbol[epi.core])
cof_kept = set(cof.Symbol[~cof.Family.isin(DROP_FAMILIES)])

genes = sorted(tf | epi_core | cof_kept | set(HAND))
d = pd.DataFrame({"gene": genes})
d["tf_lambert"] = d.gene.isin(tf)
d["epifactors"] = d.gene.isin(epi.HGNC_symbol)
d["cofactor_animaltfdb"] = d.gene.isin(cof.Symbol)
d = d.merge(cof.rename(columns={"Symbol": "gene", "Family": "cofactor_family"}), on="gene", how="left")
d = d.merge(epi.rename(columns={"HGNC_symbol": "gene"}), on="gene", how="left").fillna("")
d["class"] = [("TF" if t else "epigenetic" if g in epi_core else "cofactor") for g, t in zip(d.gene, d.tf_lambert)]
d["note"] = d.gene.isin(added.Symbol).map({True: "cofactor added by hand (missing from AnimalTFDB 4)", False: ""})
for g, n in HAND.items():
    d.loc[d.gene == g, "note"] = n
d = d[["gene", "class", "tf_lambert", "epifactors", "cofactor_animaltfdb", "cofactor_family", "epi_function", "epi_complex", "note"]]
d.to_csv(A / "regulators.tsv", sep="\t", index=False)
print(len(d), "genes;", d["class"].value_counts().to_dict())
