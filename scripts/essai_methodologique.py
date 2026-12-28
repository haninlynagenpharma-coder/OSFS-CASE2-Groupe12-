"""Essai méthodologique IHC : reproduction en Python de Colour Deconvolution (H DAB) d'ImageJ.
Usage (depuis la racine du dépôt) : python scripts/essai_methodologique.py"""
import numpy as np, pandas as pd
from PIL import Image

H = np.array([0.650, 0.704, 0.286]); D = np.array([0.268, 0.570, 0.776])
H, D = H / np.linalg.norm(H), D / np.linalg.norm(D)
R = np.sqrt(np.clip(1 - H**2 - D**2, 0, None)); R /= np.linalg.norm(R)
M = np.array([H, D, np.where(R == 0, 0.001, R)])
Q = np.linalg.inv(M)

def composantes(nom):
    rgb = np.array(Image.open(f"images/{nom}.tif").convert("RGB"), dtype=float)
    od = -255 * np.log((rgb + 1) / 255) / np.log(255)
    conc = od @ Q
    out = np.exp(-(conc - 255) * np.log(255) / 255)
    return np.floor(np.clip(out, 0, 255) + 0.5).astype(np.uint8)

lignes = []
for nom in ["IHC_NEG_01", "IHC_POS_01", "IHC_TRT_01"]:
    c = composantes(nom)
    for i, comp in enumerate(["Hematoxyline", "DAB"]):
        for seuil in (100, 120, 140, 150):
            lignes.append((nom, comp, seuil, round(100 * (c[..., i] <= seuil).mean(), 3)))
t = pd.DataFrame(lignes, columns=["image", "composante", "seuil_max", "area_pct"])
t.to_csv("results/essai_methodologique.csv", index=False)

# Validation : les neuf valeurs Fiji (DAB, seuil 0-120) doivent être reproduites
fiji = pd.read_csv("fiji_results.csv").query("metric == 'dab_area_pct'")
v = fiji[["image", "value"]].rename(columns={"value": "fiji_pct"})
v["python_pct"] = [round(100 * (composantes(n[:-4])[..., 1] <= 120).mean(), 3) for n in v.image]
v.to_csv("results/validation_fiji_python.csv", index=False)
print(v.to_string(index=False))
assert len(v) == 9 and ((v.fiji_pct - v.python_pct).abs() < 0.0015).all(), "écart avec Fiji"
print(t.pivot(index=["image", "composante"], columns="seuil_max", values="area_pct"))
