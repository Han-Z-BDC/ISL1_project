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
One class per gene, in the order TF > epigenetic > cofactor (user, 2026-12-02); the membership columns keep every source.
EpiFactors genes whose function is RNA modification only are kept, with epi_function showing it.
Writes study_config/annotation/regulators.tsv (reruns overwrite): gene, class, tf_lambert, epifactors, cofactor_animaltfdb,
  cofactor_family, epi_function, epi_complex, note
Run (Mac or Alpine, light): python analysis/scripts/build_regulator_list.py   (from scRNAseq/)
"""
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

genes = sorted(tf | set(cof.Symbol) | set(epi.HGNC_symbol))
d = pd.DataFrame({"gene": genes})
d["tf_lambert"] = d.gene.isin(tf)
d["epifactors"] = d.gene.isin(epi.HGNC_symbol)
d["cofactor_animaltfdb"] = d.gene.isin(cof.Symbol)
d = d.merge(cof.rename(columns={"Symbol": "gene", "Family": "cofactor_family"}), on="gene", how="left")
d = d.merge(epi.rename(columns={"HGNC_symbol": "gene"}), on="gene", how="left").fillna("")
d["class"] = [("TF" if t else "epigenetic" if e else "cofactor") for t, e in zip(d.tf_lambert, d.epifactors)]
d["note"] = d.gene.isin(added.Symbol).map({True: "cofactor added by hand (missing from AnimalTFDB 4)", False: ""})
d = d[["gene", "class", "tf_lambert", "epifactors", "cofactor_animaltfdb", "cofactor_family", "epi_function", "epi_complex", "note"]]
d.to_csv(A / "regulators.tsv", sep="\t", index=False)
print(len(d), "genes;", d["class"].value_counts().to_dict())
