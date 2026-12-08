import argparse,random,re,warnings
from pathlib import Path
import numpy as np
import pandas as pd
import tifffile
from scipy import ndimage as ndi
from skimage import filters,io,measure,morphology,transform
warnings.filterwarnings("ignore")

# ===== 1. REGLAGES =====
BACTERIES={"FA":"Guy11 seul","B1":"P. fungorum","B2":"B. gladioli","B3":"B. plantarii","B4":"P. unamae","B5":"TER6","B6":"E. coli DH5"}
TAILLE_PIXEL_UM=None
ECHELLE=0.5
DECALAGE=(0,10)
SEUIL_BLOC=0.45
TAILLE_MIN_BLOC=0.005
SEUIL_CLASSE_BLOC=0.20
SEUIL_CLASSE_MIXTE=0.03
MYCELIUM_MIN=0.02
MOTIF=re.compile(r"^(?P<cond>[A-Za-z]+\d*)_(?P<temps>T\d)_(?P<rep>R\d)_(?P<sect>D\d)_(?P<zone>Z\d)_(?P<type>ROS|BF)$",re.I)
CLES=["bits","vert_champ","signal_mycelium","signal_hyphes","signal_bloc","vert_mycelium","fond_vert","part_hyphes","part_bloc","part_mycelium","part_artefact","classe_auto","nettete_bf","alerte"]

# ===== 2. LECTURE ET MASQUES =====
def charger(chemin):
    a=tifffile.imread(chemin)
    return a.astype(np.float32)/np.iinfo(a.dtype).max,a.dtype.itemsize*8
def reduire(img):
    return transform.rescale(img,ECHELLE,anti_aliasing=True,preserve_range=True)
def masques(bf):
    sombre=morphology.remove_small_objects(filters.gaussian(bf,3)<SEUIL_BLOC*np.percentile(bf,95),30)
    etiq=measure.label(sombre)
    bloc=np.zeros_like(sombre);artefact=np.zeros_like(sombre)
    for r in measure.regionprops(etiq):
        if r.area>=TAILLE_MIN_BLOC*bf.size:bloc[etiq==r.label]=True
        else:artefact[etiq==r.label]=True
    bloc=morphology.binary_closing(bloc,morphology.disk(5))
    artefact=morphology.binary_dilation(artefact,morphology.disk(10))
    corr=bf/filters.gaussian(bf,40)
    crete=filters.sato(filters.gaussian(np.abs(corr-filters.gaussian(corr,8)),1.5),sigmas=(2,3),black_ridges=False)
    s=filters.threshold_otsu(crete)
    hyphes=filters.apply_hysteresis_threshold(crete,0.6*s,s)&~bloc&~artefact
    etiq=measure.label(hyphes)
    pres=ndi.distance_transform_edt(~artefact)<25
    garder=[r.label for r in measure.regionprops(etiq) if r.area>=150 and (r.major_axis_length>=40 or r.area>=600) and pres[tuple(r.coords.T)].mean()<0.5]
    return np.isin(etiq,garder),bloc,artefact,float(np.var(filters.laplace(corr))*1e3)

# ===== 3. MESURES ET IMAGE DE CONTROLE =====
def fond_local(vert,exclu,sigma=25):
    p=(~exclu).astype(np.float32)
    return filters.gaussian(vert*p,sigma)/np.maximum(filters.gaussian(p,sigma),1e-3)
def moyenne(x,m):
    return float(x[m].mean()) if m.any() else np.nan
def norm(x,lo,hi):
    return np.clip((x-lo)/(hi-lo),0,1)
def traiter_paire(f_ros,f_bf,dossier_ctrl):
    ros,bits=charger(f_ros);bf,_=charger(f_bf)
    vert=reduire(ros[...,1] if ros.ndim==3 else ros)
    bf=reduire(bf.mean(axis=2) if bf.ndim==3 else bf)
    vert=ndi.shift(vert,np.array(DECALAGE)*ECHELLE,mode="nearest")
    hyphes,bloc,artefact,nettete=masques(bf)
    mycelium=hyphes|bloc
    fond=fond_local(vert,morphology.binary_dilation(mycelium|artefact,morphology.disk(3)))
    net=vert-fond
    part_bloc=float(bloc.mean());part_myc=float(mycelium.mean())
    alerte=[]
    if part_myc<MYCELIUM_MIN:alerte.append("presque pas de champignon détecté")
    res=dict(bits=bits,vert_champ=float(vert.mean()),signal_mycelium=moyenne(net,mycelium),signal_hyphes=moyenne(net,hyphes),signal_bloc=moyenne(net,bloc),vert_mycelium=moyenne(vert,mycelium),fond_vert=moyenne(fond,mycelium),part_hyphes=float(hyphes.mean()),part_bloc=part_bloc,part_mycelium=part_myc,part_artefact=float(artefact.mean()),classe_auto="bloc" if part_bloc>SEUIL_CLASSE_BLOC else "mixte" if part_bloc>SEUIL_CLASSE_MIXTE else "hyphes",nettete_bf=nettete,alerte="; ".join(alerte))
    if TAILLE_PIXEL_UM:res["surface_mycelium_um2"]=part_myc*(bf.shape[0]/ECHELLE)*(bf.shape[1]/ECHELLE)*TAILLE_PIXEL_UM**2
    g=np.dstack([norm(bf,*np.percentile(bf,[1,99.5]))]*3)*0.6
    g[hyphes]=[1,0.85,0];g[bloc]=[0.9,0.2,0.2];g[artefact]=[0.2,0.5,1]
    d=np.zeros_like(g);d[...,1]=norm(vert,0,0.5)
    d[mycelium^morphology.binary_erosion(mycelium)]=[1,1,1]
    planche=transform.rescale(np.hstack([g,np.ones((bf.shape[0],8,3)),d]),0.6,channel_axis=2,anti_aliasing=True)
    io.imsave(Path(dossier_ctrl)/(Path(f_ros).stem.replace("_ROS","")+".jpg"),(planche*255).astype(np.uint8),quality=85,check_contrast=False)
    return res
def preparer_notation(paires,n,dossier):
    dossier=Path(dossier);dossier.mkdir(exist_ok=True)
    random.seed(2026)
    cle,grille=[],[]
    for i,(nom,f_ros,f_bf) in enumerate(random.sample(paires,min(n,len(paires))),1):
        code=f"image_{i:02d}"
        ros,_=charger(f_ros);bf,_=charger(f_bf)
        v=reduire(ros[...,1] if ros.ndim==3 else ros);b=reduire(bf.mean(axis=2) if bf.ndim==3 else bf)
        vi=np.zeros(v.shape+(3,));vi[...,1]=norm(v,0,0.5)
        bi=np.dstack([norm(b,*np.percentile(b,[1,99.5]))]*3)
        p=transform.rescale(np.hstack([bi,np.ones((b.shape[0],8,3)),vi]),0.6,channel_axis=2,anti_aliasing=True)
        io.imsave(dossier/f"{code}.jpg",(p*255).astype(np.uint8),quality=85,check_contrast=False)
        cle.append(dict(image=code,fichier=nom))
        grille.append(dict(image=code,etat_hyphes_mixte_bloc="",intensite_ROS_0_a_3="",commentaire=""))
    pd.DataFrame(grille).to_excel(dossier/"grille_notation.xlsx",index=False)
    pd.DataFrame(cle).to_csv(dossier.parent/"cle_notation_NE_PAS_OUVRIR.csv",index=False)
    print(f"{len(cle)} images à noter dans {dossier}")

# ===== 4. PROGRAMME PRINCIPAL =====
def lister_paires(dossier):
    paires,ignores=[],[]
    for f in sorted(Path(dossier).rglob("*.tif")):
        m=MOTIF.match(f.stem)
        if not m:ignores.append(f.name);continue
        if m["type"].upper()!="ROS":continue
        f_bf=f.with_name(f.stem[:-3]+"BF"+f.suffix)
        if not f_bf.exists():ignores.append(f.name+" (pas d'image BF)");continue
        paires.append((f.stem[:-4],f,f_bf))
    if ignores:print(f"{len(ignores)} fichier(s) ignoré(s), par ex. : {ignores[:3]}")
    return paires
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--dossier",required=True)
    ap.add_argument("--sortie",default="resultats")
    ap.add_argument("--notation",type=int,default=0)
    a=ap.parse_args()
    sortie=Path(a.sortie);ctrl=sortie/"controles";ctrl.mkdir(parents=True,exist_ok=True)
    csv=sortie/"resultats.csv"
    deja=set(pd.read_csv(csv)["image"]) if csv.exists() else set()
    paires=lister_paires(a.dossier)
    print(f"{len(paires)} paires trouvées, {len(deja)} déjà traitées")
    for k,(nom,f_ros,f_bf) in enumerate(paires,1):
        if nom in deja:continue
        m=MOTIF.match(f_ros.stem);code=m["cond"].upper()
        info=dict(image=nom,condition=code,bacterie=BACTERIES.get(code,code),temps=m["temps"].upper(),replicat=m["rep"].upper(),secteur=m["sect"].upper(),zone=m["zone"].upper())
        try:res=traiter_paire(f_ros,f_bf,ctrl)
        except Exception as e:res={**dict.fromkeys(CLES,np.nan),"alerte":f"ERREUR : {e}"}
        pd.DataFrame([{**info,**res}]).to_csv(csv,mode="a",index=False,header=not csv.exists())
        print(f"[{k}/{len(paires)}] {nom} {res.get('classe_auto','')} {res.get('alerte','')}")
    if a.notation:preparer_notation(paires,a.notation,sortie/"notation")
    print("Terminé. Résultats :",csv)
if __name__=="__main__":
    main()
