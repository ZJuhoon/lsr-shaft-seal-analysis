import math
import re
import sys
from collections import Counter
from pathlib import Path

NUMBER = r'[-+]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][-+]?[0-9]+)?'
REF = re.compile(r'#(\d+)')

def reach(records, anchors, accepted=None):
    seen = set()
    open_ids = list(anchors)
    while open_ids:
        index = open_ids.pop()
        if index in seen or index not in records:
            continue
        seen.add(index)
        for child in references(records[index]):
            if accepted is None or accepted(records.get(child, '')):
                open_ids.append(child)
    return seen

def references(body):
    return [int(value) for value in REF.findall(body)]

def point(body):
    match = re.search(r"\(\s*'[^']*'\s*,\s*\(([^()]*)\)", body)
    if match is None:
        return ()
    return tuple(float(n) for n in match[1].split(','))

def span(points):
    rows = [(math.hypot(p[0],p[1]),p[2]) for p in points if len(p)==3]
    return 'r %.4f..%.4f z %.4f..%.4f' % (min(x[0] for x in rows),max(x[0] for x in rows),min(x[1] for x in rows),max(x[1] for x in rows)) if rows else ''

def entity_type(text):
    match = re.match(r'\s*\(?\s*([A-Z0-9_]+)', text)
    return match[1] if match else ''

records={int(k):body for k,body in re.findall(r'^\s*#(\d+)\s*=\s*(.*?)\s*;',Path(sys.argv[1]).read_text(encoding='ascii',errors='ignore'),re.M|re.S)}
anchors=[int(x) for x in sys.argv[2:]]
for a in anchors:
    print(a,records[a][:500])
    items=reach(records,[a])
    faces=sorted(i for i in items if entity_type(records[i])=='ADVANCED_FACE')
    types=Counter()
    for f in faces:
        ids=references(records[f])
        if not ids:continue
        s=ids[-1]
        types[entity_type(records[s])]+=1
        ids1=reach(records,ids[:-1],lambda text: entity_type(text) not in {'PCURVE','DEFINITIONAL_REPRESENTATION','DIRECTION','VECTOR'})
        vertices=[]
        for j in ids1:
            if entity_type(records[j])=='VERTEX_POINT':
                vertices.extend(point(records[k]) for k in references(records[j]))
        if not vertices:
            continue
        coordinates=[point(records[k]) for k in reach(records,[s]) if entity_type(records[k])=='CARTESIAN_POINT']
        print(f'FACE #{f:6d} {span(vertices)}   SURF #{s:6d} {entity_type(records[s])} '+
              (records[s][:156] if entity_type(records[s]) in ('CYLINDRICAL_SURFACE','CONICAL_SURFACE','PLANE') else span(coordinates)))
    print('FACE_COUNTS',types)
for i in (68670,71421):
    if i in records:
        print('TRANSFORM',i,records[i],[(k,records[k]) for k in references(records[i])])