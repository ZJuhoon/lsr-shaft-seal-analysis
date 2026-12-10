"""Validate Mechanical APDL nodal results and publish flow data and a scientific plot."""
import argparse
import csv
from math import isfinite, pi
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import LogFormatterMathtext, NullLocator
import numpy as np

from leak_physics import (
    GAPS_UM, MATERIALS, LENGTH_M, PRESSURE_GRADIENT, PRESSURE_PA, RADIUS_M,
    TARGET_UL_MIN, TEMPERATURE_C, TO_MICROLITERS_PER_MINUTE, carreau_constants,
    flow_for_slit, shear_rate_at_stress,
)


def read_node_profile(path, grade, gap_um, expected_elements):
    with path.open(encoding='ascii', newline='') as handle:
        rows = list(csv.reader(handle))
    elements, iterations, change, velocity_change = map(float, rows[0])
    profile = np.array([list(map(float, row)) for row in rows[1:]])
    if int(elements) != expected_elements or len(profile) != expected_elements + 1:
        raise ValueError(f'Incorrect mesh size in {path.name}')
    node_index, normalized_r, u_lower, u_upper = profile.T
    if not np.array_equal(node_index, np.arange(1, expected_elements + 2)):
        raise ValueError(f'Incorrect node order in {path.name}')
    if not np.allclose(normalized_r, np.linspace(0, 1, len(profile))) or np.any(~np.isfinite(profile)):
        raise ValueError(f'Unexpected radial coordinates or velocity in {path.name}')
    if np.any(u_lower[[0, -1]] != 0) or np.any(u_upper[[0, -1]] != 0) or np.min(u_lower) < 0 or np.min(u_upper) < 0:
        raise ValueError(f'No-slip or pressure-driven flow validation failed in {path.name}')
    if not isfinite(change) or change >= 2.0e-8 or not isfinite(velocity_change):
        raise ValueError(f'Nonlinear viscosity iteration failed to converge in {path.name}')
    material = MATERIALS[grade]
    gap_m = gap_um * 1e-6
    eta_zero, _ = carreau_constants(material)
    reference_u = PRESSURE_GRADIENT * gap_m**2 / eta_zero
    radii = RADIUS_M + gap_m * normalized_r
    # Two-point Gauss integration recovers the exact r-weighted integral of
    # the straight-sided elements with velocity linear between their nodes.
    width = np.diff(normalized_r)
    r_a, r_b = radii[:-1], radii[1:]
    q_values = []
    for normalized_u in (u_lower, u_upper):
        speed = normalized_u * reference_u
        u_a, u_b = speed[:-1], speed[1:]
        integral = np.sum(width * (2*r_a*u_a + r_a*u_b + r_b*u_a + 2*r_b*u_b) / 6)
        q_values.append(float(2 * pi * gap_m * integral))
    imbalance = abs(q_values[1] - q_values[0]) / q_values[0]
    if imbalance > 2.0e-7:
        raise ValueError(f'Axial uniformity check failed in {path.name}')
    q = q_values[0] * TO_MICROLITERS_PER_MINUTE
    slit = flow_for_slit(gap_um, material)
    return {
        'grade': grade, 'radial_gap_um': gap_um, 'radial_elements': int(elements),
        'iterations': int(iterations), 'max_viscosity_change_frac': change,
        'volume_m3_s': q_values[0], 'volume_uL_min': q,
        'mass_mg_min': q * material.density / 1000, 'maximum_velocity_um_s': max(u_lower) * reference_u * 1e6,
        'wall_shear_rate_reference_s_1': shear_rate_at_stress(PRESSURE_GRADIENT * gap_m / 2, material),
        'axial_flux_difference_frac': imbalance, 'reference_planar_uL_min': slit,
        'relative_difference_pct': 100 * (q / slit - 1),
    }


def source_name(grade, gap_um, n):
    return f'LSR{grade}_h{gap_um:g}_r{n}'.replace('.', 'p') + '.csv'


def source_case(source_dir, grade, gap_um, n=64):
    return read_node_profile(source_dir / source_name(grade, gap_um, n), grade, gap_um, n)


def threshold_at(rows, grade):
    ordered = sorted((row['radial_gap_um'], row['volume_uL_min']) for row in rows if row['grade'] == grade)
    gaps, flows = (np.array(values) for values in zip(*ordered))
    if np.any(np.diff(flows) <= 0) or not flows[0] < TARGET_UL_MIN < flows[-1]:
        raise ValueError('The computed range must bracket the comparison flow and be monotone.')
    return float(np.exp(np.interp(np.log(TARGET_UL_MIN), np.log(flows), np.log(gaps))))


def write_csv(path, columns, records):
    with path.open('w', encoding='utf-8-sig', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(columns)
        writer.writerows(records)


def chart(rows, thresholds, path):
    font_manager.fontManager.addfont(r'C:\Windows\Fonts\msyh.ttc')
    family = font_manager.FontProperties(fname=r'C:\Windows\Fonts\msyh.ttc').get_name()
    plt.rcParams.update({'font.family': family, 'axes.unicode_minus': False, 'font.size': 11})
    ink, light, gray, limit = '#16283c', '#dbe3ed', '#516378', '#61728a'
    colors = {'4350': '#126169', '4370': '#b74d34'}
    markers = {'4350': 'o', '4370': 's'}
    fig = plt.figure(figsize=(12.6, 6.8), facecolor='#f7f9fc')
    gridspec = fig.add_gridspec(1, 2, width_ratios=(1.15, 1), left=.09, right=.962, bottom=.195, top=.755, wspace=.32)
    left, right = fig.add_subplot(gridspec[0]), fig.add_subplot(gridspec[1])
    fig.text(.09, .923, '主轴与 V 型填料间隙对硅胶漏量的影响', fontsize=22, fontweight='bold', color=ink)
    fig.text(.09, .866, '压差 20 MPa   ·   40 °C   ·   主轴直径 22 mm   ·   三道内唇等效流路长 15 mm', color=gray, fontsize=11.3)
    for axes, subtitle in ((left, '1–15 µm 全范围'), (right, '0.10 µL/min 附近')):
        axes.set_title(subtitle, loc='left', fontweight='bold', color=ink, fontsize=13, pad=11)
        axes.set_facecolor('#ffffff')
        axes.set_axisbelow(True)
        axes.grid(axis='y', which='major', color=light, linewidth=.75)
        axes.spines[['top', 'right']].set_visible(False)
        for name in ('left', 'bottom'):
            axes.spines[name].set_color('#9eacbe')
        axes.tick_params(labelcolor=gray, color='#9eacbe', length=3)
        axes.set_xlabel('单边径向间隙 h (µm)', color=ink, labelpad=9)
        axes.set_ylabel('体积漏量 Q (µL/min)', color=ink, labelpad=9)
        axes.axhline(TARGET_UL_MIN, color=limit, linestyle='--', linewidth=1.05, zorder=2)
    for grade, color in colors.items():
        group = sorted((row for row in rows if row['grade'] == grade), key=lambda row: row['radial_gap_um'])
        x = [p['radial_gap_um'] for p in group]
        y = [p['volume_uL_min'] for p in group]
        for axes in (left, right):
            axes.plot(x, y, color=color, linewidth=1.9, marker=markers[grade], markersize=4.4,
                      markeredgecolor='white', markeredgewidth=.65, label=f'Silbione LSR {grade}', zorder=3)
        critical = thresholds[grade]
        right.plot(critical, TARGET_UL_MIN, marker=markers[grade], markersize=8, markerfacecolor='white',
                   markeredgecolor=color, markeredgewidth=1.8, zorder=6)
        right.vlines(critical, 0, TARGET_UL_MIN, linestyles=':', colors=color, alpha=.7, linewidth=1.1, zorder=3)
        dx = -10 if grade == '4350' else 10
        right.annotate(f'{critical:.2f} µm', (critical, TARGET_UL_MIN), xytext=(dx, 11), textcoords='offset points',
                       ha='right' if dx < 0 else 'left', fontsize=11, color=color, fontweight='bold',
                       bbox={'facecolor': 'white', 'edgecolor': 'none', 'pad': 0.5, 'alpha': .9}, zorder=7)
    left.set_yscale('log')
    left.set_xlim(.8, 15.4)
    left.set_ylim(1.3e-4, 28)
    left.set_xticks([1, 2, 4, 6, 8, 10, 12, 15])
    left.set_yticks([1e-3, 1e-2, 1e-1, 1, 10])
    left.yaxis.set_major_formatter(LogFormatterMathtext())
    left.yaxis.set_minor_locator(NullLocator())
    left.legend(loc='upper left', frameon=False, fontsize=9.5, labelcolor=ink, borderaxespad=.85)
    right.set_xlim(3.0, 6.25)
    right.set_ylim(0, .43)
    right.set_xticks(np.arange(3, 6.01, .5))
    right.set_yticks([0, .1, .2, .3, .4])
    fig.text(.09, .067, '点为 ANSYS Mechanical APDL 计算，连线用于读数。虚线为选定的漏量对照值 0.10 µL/min。', fontsize=9.6, color=gray)
    fig.text(.09, .031, '按贯通且周向均匀的环隙、静止壁面和等温稳态计算。两种硅胶的流变参数来自 Ou 等（2017）。', fontsize=9.6, color=gray)
    fig.savefig(path, dpi=215, facecolor=fig.get_facecolor())
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    home = Path(__file__).resolve().parent
    raw = home / 'nodal_results' if (home / 'nodal_results').is_dir() else home
    rows = [source_case(raw, grade, gap) for gap in GAPS_UM for grade in MATERIALS]
    rows.extend([source_case(raw, '4350', 4.224), source_case(raw, '4370', 5.05)])
    mesh_check = [source_case(raw, '4350', 5, n) for n in (32, 64, 128)]
    thresholds = {grade: threshold_at(rows, grade) for grade in MATERIALS}
    volume = lambda row: row['volume_uL_min']
    max_difference = max(abs(row['relative_difference_pct']) for row in rows)
    mesh_difference = abs(volume(mesh_check[2]) / volume(mesh_check[1]) - 1) * 100
    if max_difference > 0.1 or mesh_difference > 0.1:
        raise ValueError('Flow matches neither the analytical reference nor mesh convergence criterion.')
    if Path(home / 'annular_flow.out').exists():
        notes = (home / 'annular_flow.out').read_text(encoding='ascii', errors='ignore')
        if 'RUN COMPLETED' not in notes or not any('=          0' in line for line in notes.splitlines() if 'NUMBER OF ERROR   MESSAGES' in line):
            raise ValueError('MAPDL log does not show successful completion.')
    dest_data, dest_plot = args.output / '03_数据', args.output / '02_图表'
    dest_data.mkdir(exist_ok=True, parents=True)
    dest_plot.mkdir(exist_ok=True, parents=True)
    columns = list(rows[0])
    for path, selection in [('间隙漏量_APDL.csv', rows), ('5微米网格收敛.csv', mesh_check)]:
        write_csv(dest_data / path, columns, [[row[k] for k in columns] for row in selection])
    materials = []
    for grade, material in MATERIALS.items():
        eta0, lam = carreau_constants(material)
        materials.append([grade, TEMPERATURE_C, material.density, eta0, lam, material.a, material.n])
    write_csv(dest_data / '液态硅胶流变参数.csv', ['grade', 'temperature_C', 'density_kg_m3', 'eta0_Pa_s', 'lambda_s', 'a', 'n'], materials)
    write_csv(dest_data / '漏量阈值对应间隙.csv', ['grade', 'comparison_flow_uL_min', 'radial_gap_um'],
              [[grade, TARGET_UL_MIN, gap] for grade, gap in thresholds.items()])
    chart(rows, thresholds, dest_plot / '主轴与V型填料间隙_硅胶漏量.png')
    print(f'{len(rows)} APDL gap points, {len(mesh_check)} mesh densities, maximum slit deviation {max_difference:.5f}%, grid difference {mesh_difference:.5f}%')
    print('Threshold (um):', thresholds)
    for gap in [2, 4, 5, 6, 8, 10]:
        print(gap, *(f'{volume(row):.7g}' for row in rows if row['radial_gap_um'] == gap))
    print('Wall shear rate range (s^-1):', min(x['wall_shear_rate_reference_s_1'] for x in rows), max(x['wall_shear_rate_reference_s_1'] for x in rows))


if __name__ == '__main__':
    main()