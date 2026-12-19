"""
Shuffle XYZ
===========================

This example shows how to shuffle structures randomly

provided by Kick-H
"""
import random
from pathlib import Path

from ase.io import read, write

train_ratio = 0.8
rand = True

DATA_DIR = Path(__file__).resolve().parent / "data" if "__file__" in globals() else Path("data")
frames = read(str(DATA_DIR / 'train.xyz'), ':')
if rand:
    random.shuffle(frames)

# Keep the bundled datasets intact when running from the data directory.
output = Path('shuffled') if Path.cwd().resolve() == DATA_DIR.resolve() else Path('.')
output.mkdir(exist_ok=True)
split = int(len(frames) * train_ratio)
write(str(output / 'train.xyz'), frames[:split])
write(str(output / 'test.xyz'), frames[split:])
