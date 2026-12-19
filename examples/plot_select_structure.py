"""
Select structures
===========================

This example shows how to select structures from dataset
"""
from pathlib import Path

from pynep.calculate import NEP
from pynep.select import FarthestPointSample
from ase.io import read, write
import numpy as np
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA


DATA_DIR = Path(__file__).resolve().parent / "data" if "__file__" in globals() else Path("data")
a = read(str(DATA_DIR / "data.traj"), ":")
calc = NEP(DATA_DIR / "C_2022_NEP3.txt")
print(calc)
des = np.array([np.mean(calc.get_descriptor(i), axis=0) for i in a])
sampler = FarthestPointSample(min_distance=0.05)
selected_i = sampler.select(des, [])
write("selected.traj", [a[i] for i in selected_i])

reducer = PCA(n_components=2)
reducer.fit(des)
proj = reducer.transform(des)
plt.scatter(proj[:, 0], proj[:, 1], label="all data")
selected_proj = reducer.transform(np.array([des[i] for i in selected_i]))
plt.scatter(selected_proj[:, 0], selected_proj[:, 1], label="selected data")
plt.legend()
plt.axis("off")
plt.savefig("select.png")
