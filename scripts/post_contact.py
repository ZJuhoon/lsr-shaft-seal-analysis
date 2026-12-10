"""Reconstruct deformed gap with nodes of both surfaces from archived MAPDL solves."""
import csv
from collections import defaultdict, namedtuple
from pathlib import Path

import numpy as np


Segment = namedtuple('Segment', 'ring element z0 zm z1 gap0 gapm gap1 pressure status area')
WEARS = [0] + list(range(20, 31))
GUARD_UM = 0.0


def csv_rows(path, rows):
    if not rows:
        return
    with path.open('w', encoding='utf-8-sig', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def segment(real, eid, reference, deformed, cpres, stat, shaft):
    order = np.argsort(deformed[:, 1])
    deformed = deformed[order]
    if deformed[0, 1] < shaft[0, 1] or deformed[-1, 1] > shaft[-1, 1]:
        raise ValueError('Shaft target profile does not cover the contact line')
    gaps = 1000 * (deformed[:, 0] - np.interp(deformed[:, 1], shaft[:, 1], shaft[:, 0]))
    area = 2 * np.pi * np.mean(reference[:, 0]) * np.ptp(reference[:, 1])
    return Segment(int(real) - 2, int(eid), *deformed[:, 1], *gaps, max(cpres, 0), stat, area)


def read_static(directory, wear):
    pairs = np.loadtxt(str(directory / f'defo_eq{wear}.csv'), delimiter=',', usecols=range(12))
    nodal = np.loadtxt(str(directory / f'nodes_defo_eq{wear}.csv'), delimiter=',')
    shaft_data = nodal[(nodal[:, 0] == 2) & (abs(nodal[:, 2] - 11) < 1e-6), 2:]
    shaft = shaft_data[:, :2] + shaft_data[:, 2:]
    shaft = shaft[np.argsort(shaft[:, 1])]
    packing = nodal[nodal[:, 0] == 1, 2:]
    segments = []
    for row in pairs[np.isin(pairs[:, 1], [3, 4, 5])]:
        eid, real = row[:2]
        first, last = row[2:6], row[6:10]
        reference_mid = (first[:2] + last[:2]) / 2
        delta = np.max(abs(packing[:, :2] - reference_mid), axis=1)
        select = np.where(delta < 2e-6)[0]
        if len(select) != 1:
            raise ValueError(f'Static case {wear}, element {eid:g} has {len(select)} midside matches')
        points = np.vstack((first, packing[select[0]], last))
        pressure, status = row[10:12]
        segments.append(segment(real, eid, points[:, :2], points[:, :2] + points[:, 2:], pressure, status, shaft))
    return sorted(segments, key=lambda item: (item.ring, item.z0))


def read_pilot(path, phase):
    data = np.loadtxt(str(path / f'{phase}_packing.csv'), delimiter=',')
    nodal = np.loadtxt(str(path / f'{phase}_shaft.csv'), delimiter=',')
    shaft = nodal[:, 1:3] + nodal[:, 3:5]
    shaft = shaft[np.argsort(shaft[:, 1])]
    segments = []
    for eid in np.unique(data[:, 0]):
        rows = data[data[:, 0] == eid]
        if len(rows) != 3:
            raise ValueError(f'Expected 3 contact nodes for element {eid:g}')
        reference = rows[:, 4:6]
        deformed = reference + rows[:, 6:8]
        segments.append(segment(rows[0, 1], eid, reference, deformed, *rows[0, 8:10], shaft))
    return sorted(segments, key=lambda item: (item.ring, item.z0))


def quadratic_minimum(segment_data):
    ys = (segment_data.gap0, segment_data.gapm, segment_data.gap1)
    slope1 = (ys[1] - ys[0]) / (segment_data.zm - segment_data.z0)
    slope2 = (ys[2] - ys[1]) / (segment_data.z1 - segment_data.zm)
    curvature = (slope2 - slope1) / (segment_data.z1 - segment_data.z0)
    lowest = min(ys)
    if curvature > 0:
        dz = .5 * (segment_data.zm - segment_data.z0 - slope1 / curvature)
        if 0 < dz < segment_data.z1 - segment_data.z0:
            lowest = min(lowest, ys[0] + dz * (slope1 + curvature * (dz - (segment_data.zm - segment_data.z0))))
    return lowest


def summarize(wear, phase, segments):
    result = []
    for ring in (1, 2, 3):
        elements = [element for element in segments if element.ring == ring]
        if len(elements) != 29:
            raise ValueError(f'Expected 29 elements, found {len(elements)} at wear {wear}, lip R{ring}')
        minimum = min(elements, key=quadratic_minimum)
        peak = max(elements, key=lambda element: element.pressure)
        avg = sum(element.pressure * element.area for element in elements) / sum(element.area for element in elements)
        total_load = sum(element.pressure * element.area for element in elements)
        result.append(dict(wear_um=wear, state=phase, ring=ring, elements=len(elements),
                           with_positive_pressure=sum(element.pressure > 0.01 for element in elements),
                           gap_min_um=quadratic_minimum(minimum),
                           gap_element=minimum.element, gap_z_mm=minimum.zm,
                           peak_element_mean_pn_mpa=peak.pressure, peak_element=peak.element,
                           band_mean_pn_mpa=avg, normal_load_integral_N=total_load,
                           geometry_link=(quadratic_minimum(minimum)>GUARD_UM and peak.pressure <= 0.01)))
    return result


def nodes_from_segments(segments):
    points = defaultdict(list)
    for item in segments:
        points[item.ring].extend([(item.z0, item.gap0), (item.zm, item.gapm), (item.z1, item.gap1)])
    profiles = {}
    for ring, nodes in points.items():
        coordinate = defaultdict(list)
        for z, gap in nodes:
            coordinate[round(z, 8)].append(gap)
        data = [(z, min(gaps)) for z, gaps in sorted(coordinate.items())]
        profiles[ring] = np.asarray(data)
    return profiles


def archive_results(project_root, destination, scratch):
    reference = {}
    rows, details, diagnostic = [], [], []
    for wear in WEARS:
        state = 'stationary_reference'
        segments = read_static(project_root / f'proxy_eq_wear{wear}', wear)
        reference[wear] = segments
        rows.extend(summarize(wear, state, segments))
        details.extend(dict(wear_um=wear, state=state, **item._asdict()) for item in segments)
    for wear in (27, 30):
        case = scratch / f'h{wear}_motion_pilot'
        for label, time, state in [('down', 3, 'pilot_hold'), ('up', 4, 'pilot_inject_plus_rotation')]:
            if float((case / f'{label}_time.txt').read_text().strip()) != time:
                raise ValueError(f'Pilot state {label} is not at time {time}')
            segments = read_pilot(case, label)
            diagnostic.extend(summarize(wear, state, segments))
            details.extend(dict(wear_um=wear, state=state, **item._asdict()) for item in segments)
    destination.mkdir(parents=True, exist_ok=True)
    csv_rows(destination / '三道内唇间隙与接触压力.csv', rows)
    csv_rows(destination / '接触单元数据.csv', details)
    csv_rows(destination / '旧运动预试对照.csv', diagnostic)
    return reference, rows, diagnostic


if __name__ == '__main__':
    root = Path(__file__).resolve().parent
    archive = Path('E:/ANSYS_SOLVER/seal_support_12mpa_20261208')
    _, rows, pilots = archive_results(archive, root / 'delivery' / '04_结果', root / 'structure')
    for row in rows + pilots:
        if row['wear_um'] in (0, 22, 26, 27, 30):
            print(row['state'], row['wear_um'], row['ring'], round(row['gap_min_um'], 4),
                  round(row['band_mean_pn_mpa'], 4), row['peak_element_mean_pn_mpa'], row['geometry_link'])
