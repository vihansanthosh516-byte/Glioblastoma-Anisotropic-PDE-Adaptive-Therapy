"""Sanity check of CGGA 693 (development batch): are RNA and clinical rows aligned, and does MGMT RNA behave as expected?
Added AFTER the no-go result. It changes no verdict. CGGA 325 is not read.
    CGGA_DIR=... python src/trackA_mgmt_cgga_sanity.py"""
import json
import numpy as np
from scipy.stats import mannwhitneyu
from sklearn.metrics import roc_auc_score
from trackC_mgmt_rna import CGGA,ROOT,load
import pandas as pd
clin,expr=load("693"); raw=[l.split("\t") for l in (CGGA/"CGGA.mRNAseq_693_clinical.20200506.txt").read_text(encoding="utf-8",errors="replace").replace("\r\n","\n").replace("\r","\n").split("\n") if l.strip()]
allc=pd.DataFrame(raw[1:],columns=raw[0]).set_index("CGGA_ID"); E=pd.read_csv(CGGA/"CGGA.mRNAseq_693.RSEM-genes.20200506.txt",sep="\t",index_col=0).groupby(level=0).mean(); allc=allc.loc[[i for i in allc.index if i in E.columns]]; E=E[allc.index]
L=lambda g,e=E:np.log2(e.loc[g].to_numpy(float)+1); out={}
sex=allc["Gender"].str.strip().str.lower(); k=sex.isin(["male","female"]).to_numpy(); d=L("RPS4Y1")-L("XIST"); m=(sex=="male").to_numpy()
out["all_grades_n"]=len(allc); out["sex_from_RNA_auc"]=float(roc_auc_score(m[k],d[k])); g4=allc.index.isin(clin.index)
out["sex_from_RNA_auc_labelled_GBM"]=float(roc_auc_score(m[k&g4],d[k&g4]))
idh=allc["IDH_mutation_status"].str.strip(); k=idh.isin(["Mutant","Wildtype"]).to_numpy(); out["idh_wildtype_from_low_grade_markers_auc"]={g:float(roc_auc_score((idh=="Wildtype")[k],L(g)[k])) for g in("CHI3L1","EMP3","TIMP1")}
mg=allc["MGMTp_methylation_status"].str.strip(); k=mg.isin(["methylated","un-methylated"]).to_numpy(); y=(mg=="methylated").to_numpy()
def s(n,q):
    q=q&k; out[n]=dict(n=int(q.sum()),methylated=int(y[q].sum()),auc_low_MGMT_RNA=float(roc_auc_score(y[q],-L("MGMT")[q])),p=float(mannwhitneyu(L("MGMT")[q&y],L("MGMT")[q&~y]).pvalue),median_methylated=float(np.median(L("MGMT")[q&y])),median_unmethylated=float(np.median(L("MGMT")[q&~y])))
gr=allc["Grade"].str.strip(); s("MGMT_all_grades",np.ones(len(allc),bool)); s("MGMT_WHO_II_III",gr.isin(["WHO II","WHO III"]).to_numpy()); s("MGMT_WHO_IV",(gr=="WHO IV").to_numpy())
for a in("Primary","Recurrent"): s("MGMT_WHO_IV_"+a,((gr=="WHO IV")&(allc["PRS_type"].str.strip()==a)).to_numpy())
k4=k&(gr=="WHO IV").to_numpy(); out["GBM_methylated_rate_by_IDH"]={i:[int(y[k4&(idh==i).to_numpy()].sum()),int((k4&(idh==i).to_numpy()).sum())] for i in("Mutant","Wildtype")}
rng=np.random.default_rng(0); q=np.flatnonzero((gr=="WHO IV").to_numpy()&k); b=[roc_auc_score(y[j],-L("MGMT")[j]) for j in (rng.choice(q,len(q)) for _ in range(2000)) if 0<y[j].sum()<len(j)]; out["MGMT_WHO_IV_auc_bootstrap95"]=np.percentile(b,[2.5,97.5]).tolist()
(ROOT/"output/trackC_mgmt_rna_dev/sanity.json").write_text(json.dumps(out,indent=1)+"\n"); print(json.dumps(out,indent=1))
