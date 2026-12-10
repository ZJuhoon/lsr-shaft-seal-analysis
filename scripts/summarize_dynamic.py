import csv
import math
import os
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

RUNS = {
    'h00_fpp': Path(r'E:\LSR_SolverRuns\20261209\h00_fpp'),
    'h30_nofpp': Path(r'E:\LSR_SolverRuns\20261209\h30_nofpp'),
}
OUT = Path(r'E:\LSR_主轴螺纹与往复密封分析\04_结果\三阶段MAPDL动态接触汇总')
CHART = Path(r'E:\LSR_主轴螺纹与往复密封分析\03_图表\三阶段MAPDL动态接触')
PHASES = [(4, 'hold', '20 MPa静止'), (5, 'feed', '旋转进料'),
          (6, 'inject', '轴向注射'), (7, 'return', '旋转回退')]
INNER = {3: 'R1', 4: 'R2', 5: 'R3'}
FIELDS = ['elem', 'pair', 'r1', 'z1', 'r2', 'z2', 'cpres', 'stat', 'gap', 'pen', 'fprs_i', 'fprs_j']

plt.rcParams['font.sans-serif'] = ['Microsoft YaHei', 'SimHei', 'Arial Unicode MS', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False


def read_contact(path):
    with path.open('r', encoding='ascii', errors='replace', newline='') as f:
        reader = csv.DictReader(f)
        return list(reader)


def summarize(rows, wear, phase):
    result = []
    for real, seal in INNER.items():
        group = [r for r in rows if int(float(r['pair'])) == real]
        if not group:
            continue
        weighted = 0.0
        area = 0.0
        normal_force = 0.0
        closed = 0
        max_pressure = 0.0
        max_fprs = 0.0
        max_gap = -1e9
        min_gap = 1e9
        for row in group:
            r = 0.5 * (float(row['r1']) + float(row['r2']))
            dz = abs(float(row['z2']) - float(row['z1']))
            a = 2.0 * math.pi * max(r, 0.0) * dz
            p = max(0.0, float(row['cpres']))
            status = float(row['stat'])
            gap = float(row['gap'])
            if status >= 2.0:
                closed += 1
            else:
                p = 0.0
            area += a
            weighted += p * a
            normal_force += p * a
            max_pressure = max(max_pressure, p)
            max_fprs = max(max_fprs, float(row['fprs_i']), float(row['fprs_j']))
            max_gap = max(max_gap, gap)
            min_gap = min(min_gap, gap)
        result.append({
            'wear_each_lip_um': wear,
            'phase': phase,
            'real': real,
            'seal': seal,
            'contact_elements': len(group),
            'closed_elements_stat_ge_2': closed,
            'contact_ratio': closed / float(len(group)),
            'whole_band_area_weighted_pn_MPa_open_as_zero': weighted / area if area else 0.0,
            'peak_element_pn_MPa': max_pressure,
            'axisymmetric_integral_normal_force_N': normal_force,
            'min_contact_gap_reported_mm': min_gap,
            'max_contact_gap_reported_mm': max_gap,
            'max_FPRS_NMISC35_36_MPa': max_fprs,
            'note': 'Pressure integration uses 2*pi*r*dz from contact-element line segments.'
        })
    return result


def plot_run(run_name, run_dir):
    available = [(step, key, label) for step, key, label in PHASES
                 if (run_dir / ('contact_ls%d.csv' % step)).exists()]
    if not available:
        return
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 8.2), constrained_layout=True)
    colors = {3: '#1565c0', 4: '#e67e22', 5: '#2e8b57'}
    for ax, (step, key, label) in zip(axes.flat, available):
        rows = read_contact(run_dir / ('contact_ls%d.csv' % step))
        for real, seal in INNER.items():
            group = [r for r in rows if int(float(r['pair'])) == real]
            group.sort(key=lambda r: 0.5 * (float(r['z1']) + float(r['z2'])))
            z = [0.5 * (float(r['z1']) + float(r['z2'])) for r in group]
            p = [max(0.0, float(r['cpres'])) if float(r['stat']) >= 2.0 else 0.0 for r in group]
            if z:
                ax.plot(z, p, marker='.', linewidth=1.3, markersize=3.5,
                        color=colors[real], label=seal)
        ax.set_title(label)
        ax.set_xlabel('轴向坐标 z (mm)')
        ax.set_ylabel('内唇接触压力 (MPa)')
        ax.grid(True, alpha=.25)
        ax.legend(loc='best', frameon=False)
    fig.suptitle('%s 三道填料内唇接触压力 | ANSYS MAPDL 2025 R2\n20 MPa入口，176.036 N预紧，BISO代理材料，等深磨损' % run_name,
                 fontsize=14)
    CHART.mkdir(parents=True, exist_ok=True)
    fig.savefig(CHART / (run_name + '_内唇接触压力_四阶段.png'), dpi=170)
    plt.close(fig)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    all_rows = []
    for run_name, run_dir in RUNS.items():
        wear = int(run_name.split('_')[0][1:])
        for step, phase, label in PHASES:
            path = run_dir / ('contact_ls%d.csv' % step)
            if path.exists():
                all_rows.extend(summarize(read_contact(path), wear, label))
        plot_run(run_name, run_dir)
    if all_rows:
        out_path = OUT / '三阶段动态接触压力与FPRS.csv'
        with out_path.open('w', encoding='utf-8-sig', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()))
            writer.writeheader()
            writer.writerows(all_rows)
        print(out_path)
        print('rows=%d' % len(all_rows))
    else:
        print('No contact result CSVs are available yet.')


if __name__ == '__main__':
    main()


