# Exploratory, SPENT TCGA-GBM. Physical mixture background (nonnegative, fitted on training-fold losses only) + low-purity stress by dilution with normal-like profile.
import sys
exec(open(sys.argv[3]).read().split('print("Within TRUE')[0])
from scipy.optimize import nnls
from sklearn.linear_model import LogisticRegression
G3=["CDKN2A","CDKN2B","MTAP"]; T3=x[:,[N.index(s) for s in G3]]
sets=dict(immune="PTPRC CD53 CD14 CD163 CSF1R ITGAM TYROBP FCER1G C1QA C1QB",tcell="CD3D CD3E CD2",stroma="COL1A1 COL1A2 COL3A1 DCN",endoth="PECAM1 VWF CLDN5",neuron="SNAP25 SYT1 GABRA1",oligo="MBP PLP1 MOG")
M=np.c_[tuple(np.exp(np.log(x[:,[N.index(s) for s in q.split()]]+.1).mean(1)) for q in sets.values())]
def feats(tr,M,T):
    d=tr[y[tr]==1]; sc=np.median(M[tr],0)+1e-9; X=np.c_[np.ones(len(M)),M/sc]; out=[]
    for j in range(3):
        w=1/(T[d,j]+1); c,_=nnls(X[d]*w[:,None],T[d,j]*w); out.append(np.log2(1+T[:,j])-np.log2(1+X@c))
    return np.c_[tuple(out)]
def run(M,T,Mt=None,Tt=None,reps=20):
    Mt=M if Mt is None else Mt; Tt=T if Tt is None else Tt; R={k:[] for k in("trio","mixture","trio+immune")}
    for rep in range(reps):
        p={k:np.zeros(len(y)) for k in R}
        for tr,te in StratifiedKFold(5,shuffle=True,random_state=rep).split(T,y*2+old):
            d=tr[y[tr]==1]; sc=np.median(M[tr],0)+1e-9; X=np.c_[np.ones(len(M)),M/sc]; Xt=np.c_[np.ones(len(M)),Mt/sc]; f=[];ft=[]
            for j in range(3):
                w=1/(T[d,j]+1); c,_=nnls(X[d]*w[:,None],T[d,j]*w); f.append(np.log2(1+T[:,j])-np.log2(1+X@c)); ft.append(np.log2(1+Tt[:,j])-np.log2(1+Xt@c))
            D={"trio":(np.log2(1+T),np.log2(1+Tt)),"mixture":(np.c_[tuple(f)],np.c_[tuple(ft)]),"trio+immune":(np.c_[np.log2(1+T),np.log2(1+M[:,0])],np.c_[np.log2(1+Tt),np.log2(1+Mt[:,0])])}
            for k,(a,b) in D.items(): p[k][te]=make_pipeline(StandardScaler(),LogisticRegression(max_iter=2000)).fit(a[tr],y[tr]).predict_proba(b[te])[:,1]
        for k in R: R[k].append((roc_auc_score(y,p[k]),roc_auc_score(y[old],p[k][old]),roc_auc_score(y[~old],p[k][~old]),brier_score_loss(y,p[k])))
    return {k:np.round(np.mean(v,0),3) for k,v in R.items()}
print("as measured (AUC all/old/new, Brier)",run(M,T3))
# Dilute every sample with the average of the 10 most immune-rich TRUE LOSSES = normal-cell-heavy proxy (still contains tumour RNA; a crude stand-in, not real normal tissue)
q=np.argsort(np.where(y==1,-M[:,0],np.inf))[:10]; Mb,Tb=M[q].mean(0),T3[q].mean(0); keep=np.setdiff1d(np.arange(len(y)),q)
for f in (.25,.5,.75): print("test samples diluted by",f,run(M,T3,(1-f)*M+f*Mb,(1-f)*T3+f*Tb,8))
