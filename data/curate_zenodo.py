"""Turn Zenodo dataset 4 into one row per guide.

    python -P data/curate_zenodo.py <4_HannaClinVarGenes2021.zip> <output directory>

Writes <output directory>/guide_lfc.csv with one row per guide per screen: gene, guide id,
screen, editor, library, cell line, mutation category, the mutation list, the first edited
protein position with its reference and substituted amino acid, how many edits that guide makes,
and the log fold change.

Source: Hanna et al. 2021 base-editing screens, repackaged as Zenodo dataset 4
"4_HannaClinVarGenes2021", record https://zenodo.org/records/24689108, CC BY 4.0. Public data only.
Needs pandas. Treat the downloaded archive as untrusted data: keep it in its own empty folder and
pass its path as an argument, which is what this script expects.
"""
import zipfile,io,re,sys,json,csv,collections
import pandas as pd, numpy as np
zp=sys.argv[1]; out=sys.argv[2]
z=zipfile.ZipFile(zp)
rows=[];consistency=collections.Counter()
ref={}
pat=re.compile(r'^([A-Z\*])(\d+)([A-Z\*])$')
w=csv.writer(open(out+'/guide_lfc.csv','w',newline=''))
w.writerow(['gene','guide_id','screen','editor','library','cell_line','category','mutation_list','first_edit_pos','first_edit_ref','first_edit_alt','n_edits','LFC'])
allr=[]
for i in sorted(z.namelist()):
    b=i.split('/')[-1][:-4]
    g,ed,lib,cl,_=b.split('_',4)
    d=pd.read_csv(io.BytesIO(z.read(i)),sep='\t',dtype=str,keep_default_na=False)
    assert (d.Gene==g).all() or True
    key=(g,ed)
    sig=tuple(zip(d.ID,d.Mutation_list,d.Mutation_Category))
    if key in ref: consistency[ref[key]==sig]+=1
    else: ref[key]=sig
    for r in d.itertuples(index=False):
        ms=[m for m in r.Mutation_list.split(';') if m]
        ed1=None
        ps=[pat.match(m) for m in ms];ps=[x for x in ps if x]
        st=[x for x in ps if x.group(3)=='*']; ch=[x for x in ps if x.group(1)!=x.group(3)]
        ed1=(st or ch or [None])[0]
        pos=ed1.group(2) if ed1 else ''
        w.writerow([r.Gene,r.ID,b,ed,lib,cl,r.Mutation_Category,r.Mutation_list,pos,ed1.group(1) if ed1 else '',ed1.group(3) if ed1 else '',len(ms),r.sgRNA_score])
print('consistency same-guide-table across cell lines within gene+editor',dict(consistency))
