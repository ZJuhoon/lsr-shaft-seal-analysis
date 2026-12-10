import csv
import math
import re
import sys
from pathlib import Path
from collections import Counter
import numpy as np

text=Path(sys.argv[1]).read_text(encoding='ascii',errors='ignore')
record={int(k):v for k,v in re.findall(r'^\s*#(\d+)\s*=\s*(.*?)\s*;',text,re.M|re.S)}
ref=lambda text: [int(x) for x in re.findall(r'#(\d+)',text)]

def coords(ids):
    return np.array([list(map(float,re.search(r"'[^']*'\s*,\s*\(([^()]*)\)",record[i])[1].split(','))) for i in ids])

for index in (16357, 2873):
    surface=record[index]
    grid=re.findall(r'\(\s*((?:#\d+\s*,?\s*){3,})\)',surface)
    print('surface ID', index, 'control grid',len(grid),[len(ref(s)) for s in grid[:10]])
    print('legend: number of controls, first z, last z, total turns, mm/turn, intercept, mean radius, end radii')
    for row in grid:
        xyz=coords(ref(row))
        for ordered in (xyz,):
            turn=np.unwrap(np.arctan2(ordered[:,1],ordered[:,0]))/(2*np.pi)
            z=ordered[:,2]; radii=np.hypot(ordered[:,0],ordered[:,1]);
            if np.ptp(turn)>.6:
                lead,b=np.polyfit(turn,z,1)
                print(len(z), *(round(v,7) for v in (z[0],z[-1],turn[-1]-turn[0],lead,b,radii.mean(),radii[0],radii[-1])))
    for col in zip(*(ref(row) for row in grid)):
        xyz=coords(col)
        turn=np.unwrap(np.arctan2(xyz[:,1],xyz[:,0]))/(2*np.pi)
        if np.ptp(turn)>0.6:
            z=xyz[:,2]; radii=np.hypot(xyz[:,0],xyz[:,1]); lead,b=np.polyfit(turn,z,1)
            print(len(z),*(round(v,7) for v in (z[0],z[-1],turn[-1]-turn[0],lead,b,radii.mean(),radii[0],radii[-1])))