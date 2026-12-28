"""Vérification en Python des mesures IF et des comptages (ne remplace pas les exports Fiji).
Usage (depuis la racine du dépôt) : python scripts/verification_comptages.py
Seuil 80-255, taille >= 200 px², objets en bordure exclus, trous remplis, sans Watershed."""
import numpy as np, pandas as pd
from PIL import Image
from scipy import ndimage as nd

sortie = "results/verification_python"
for champ in ["VIAB_BEFORE", "VIAB_AFTER"]:
    rgb = np.array(Image.open(f"images/{champ}.tif").convert("RGB"))
    for canal, i in [("vert", 1), ("rouge", 0)]:
        masque = nd.binary_fill_holes(rgb[..., i] >= 80)
        lab, _ = nd.label(masque, structure=np.ones((3, 3)))
        objets = []
        for k, (y, x) in enumerate(nd.find_objects(lab), 1):
            aire = int((lab[y, x] == k).sum())
            bord = y.start == 0 or x.start == 0 or y.stop == lab.shape[0] or x.stop == lab.shape[1]
            if aire >= 200 and not bord:
                objets.append((len(objets) + 1, aire))
        pd.DataFrame(objets, columns=["objet", "aire_px2"]).to_csv(f"{sortie}/comptage_{champ}_{canal}.csv", index=False)
        total = sum(1 for k, (y, x) in enumerate(nd.find_objects(lab), 1)
                    if y.start > 0 and x.start > 0 and y.stop < lab.shape[0] and x.stop < lab.shape[1])
        print(champ, canal, "taille >= 200 :", len(objets), "| sans filtre :", total)

lignes = []
for nom in ["IF_NEG_01", "IF_POS_01", "IF_TRT_01"]:
    rouge = np.array(Image.open(f"images/{nom}.tif").convert("RGB"))[..., 0]
    lignes.append((nom, round(float(rouge.mean()), 3)))
pd.DataFrame(lignes, columns=["image", "mean_red"]).to_csv(f"{sortie}/if_mean_red.csv", index=False)
print(lignes)

bleus = [np.array(Image.open(f"images/{n}.tif").convert("RGB"))[..., 2]
         for n in ["IF_NEG_01", "IF_POS_01", "IF_TRT_01"]]
assert all(np.array_equal(bleus[0], b) for b in bleus[1:]), "canaux bleus différents"
print("Canaux bleus IF identiques pixel à pixel")
