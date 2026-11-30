import json, glob, os, sys
import numpy as np, pandas as pd

HOT=[9,31,33,34,114,117]; HOT_AA='WITNIQ'
DECOY=[25,26,38,41,70,71,76,77,79,80,81,91,92,93,94,95,96,97,98,99,101]
CUT=4.5
T3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I',
'LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}

def parse_cif(path):
    cols=[]; rows=[]; inloop=False
    for line in open(path):
        s=line.strip()
        if s.startswith('_atom_site.'): cols.append(s.split('.')[1]); inloop=True; continue
        if inloop:
            if s.startswith('#') or not s: break
            rows.append(s.split())
    i={c:k for k,c in enumerate(cols)}
    out=[]
    for r in rows:
        if r[i['group_PDB']]!='ATOM': continue
        el=r[i['type_symbol']]
        if el=='H': continue
        out.append((r[i['label_asym_id']], int(r[i['label_seq_id']]), r[i['label_comp_id']],
                    float(r[i['Cartn_x']]), float(r[i['Cartn_y']]), float(r[i['Cartn_z']]),
                    float(r[i['B_iso_or_equiv']])))
    return pd.DataFrame(out, columns=['ch','seq','comp','x','y','z','b'])

def score(cif):
    df=parse_cif(cif)
    T=df[df.ch=='A']; B=df[df.ch=='B']
    seq={s:T3.get(g.comp.iloc[0],'X') for s,g in T.groupby('seq')}
    off=None
    for o in range(-20,21):
        if all(seq.get(h-o)==aa for h,aa in zip(HOT,HOT_AA)): off=o; break
    if off is None: raise SystemExit('offset not resolvable for '+cif)
    bxyz=B[['x','y','z']].to_numpy()
    contacted=set()
    for s,g in T.groupby('seq'):
        d=np.sqrt(((g[['x','y','z']].to_numpy()[:,None,:]-bxyz[None,:,:])**2).sum(-1)).min()
        if d<=CUT: contacted.add(s+off)
    hits=[h for h in HOT if h in contacted]
    dec=[d_ for d_ in DECOY if d_ in contacted]
    plddt=B.groupby('seq').b.mean().mean()
    return dict(target_offset=off, n_hotspots_hit=len(hits), hotspots_hit='|'.join(map(str,hits)),
                epitope_recovery=len(hits)/6, decoy_contact_fraction=round(len(dec)/len(DECOY),4),
                n_contacted_target_res=len(contacted), binder_plddt=round(plddt,2))

def iface_pae(cif, full_json):
    import numpy as np, json
    full=json.load(open(full_json)); pae=np.array(full['pae'])
    df=parse_cif(cif); T=df[df.ch=='A']; B=df[df.ch=='B']
    tseq=sorted(T.seq.unique()); bseq=sorted(B.seq.unique()); nT=len(tseq)
    tc={x:g[['x','y','z']].to_numpy() for x,g in T.groupby('seq')}
    bc={x:g[['x','y','z']].to_numpy() for x,g in B.groupby('seq')}
    D=np.zeros((nT,len(bseq)))
    for i,x in enumerate(tseq):
        for j,y in enumerate(bseq):
            D[i,j]=np.sqrt(((tc[x][:,None,:]-bc[y][None,:,:])**2).sum(-1)).min()
    sub=pae[np.ix_([x-1 for x in tseq],[nT+(y-1) for y in bseq])]
    sub2=pae[np.ix_([nT+(y-1) for y in bseq],[x-1 for x in tseq])].T
    m=D<=8.0
    return (float(((sub+sub2)/2)[m].mean()) if m.sum() else float('nan')), int(m.sum())


def conf(path):
    j=json.load(open(path))
    pae=j.get('chain_pair_pae_min')
    ipae=None
    if pae: ipae=float(np.mean([pae[0][1],pae[1][0]]))
    ip=j.get('chain_pair_iptm')
    return dict(iptm=j.get('iptm'), ptm=j.get('ptm'), ranking_score=j.get('ranking_score'),
                chain_pair_iptm_AB=(ip[0][1] if ip else None), interface_pae=ipae,
                fraction_disordered=j.get('fraction_disordered'), has_clash=j.get('has_clash'))

def run(folder, name):
    rows=[]
    for cif in sorted(glob.glob(os.path.join(folder,'*model_*.cif'))):
        m=cif.rsplit('model_',1)[1].split('.')[0]
        sc=json.load if False else None
        s=score(cif)
        cj=glob.glob(os.path.join(folder,f'*summary_confidences_{m}.json'))
        s.update(conf(cj[0]) if cj else {})
        fj=glob.glob(os.path.join(folder,f'*full_data_{m}.json'))
        if fj:
            ip,npairs=iface_pae(cif,fj[0]); s['interface_pae']=round(ip,4); s['n_interface_pairs']=npairs
        s.update(design=name, model=int(m))
        rows.append(s)
    return pd.DataFrame(rows).sort_values('model')

if __name__=='__main__':
    out=[]
    for folder,name in [(a.split('=')[0],a.split('=')[1]) for a in sys.argv[1:]]:
        out.append(run(folder,name))
    df=pd.concat(out)
    cols=['design','model','n_hotspots_hit','hotspots_hit','epitope_recovery','decoy_contact_fraction',
          'iptm','binder_plddt','interface_pae','ranking_score','n_contacted_target_res','target_offset']
    print(df[cols].to_string(index=False))
    df.to_csv('af3_control_scores.csv', index=False)
