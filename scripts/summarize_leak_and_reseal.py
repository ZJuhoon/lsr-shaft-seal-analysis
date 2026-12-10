"""Rebuild the leak bracket and spring-force figures from saved MAPDL and Fluent exports."""
import csv
import json
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager

from post_contact import csv_rows, read_pilot, quadratic_minimum, nodes_from_segments

PHASES = {
    'hold': ('静止满压', 3, 4),
    'feed': ('旋转进料', 4, 5),
    'inject': ('推进注射', 5, 6),
    'return': ('旋转回退', 6, 7),
}
F0 = 176.03634283
F_MAX = 230.241
PRESSURE_EPS = 1e-5
COLORS = ('#046f73', '#e27b40', '#4e67a0')
FONT = 'C:/Windows/Fonts/msyh.ttc'


def font_style():
    font = font_manager.FontProperties(fname=FONT)
    matplotlib.rcParams.update({"font.family": font.get_name(), "axes.unicode_minus": False, "axes.spines.top": False, "axes.spines.right": False, "font.size": 10, "axes.labelcolor": "#25364a", "text.color": "#192a3d", "xtick.color": "#354b61", "ytick.color": "#354b61"})


def read_rows(path):
    with path.open(encoding='utf-8-sig', newline='') as file:
        return list(csv.DictReader(file))


def last_solve(directory):
    logs = list(directory.glob('*.out'))
    if len(logs) != 1:
        raise ValueError(f'Expected exactly one solver output in {directory}')
    content = logs[0].read_text(errors='replace')
    times = re.findall(r'(?m)^ \*\*\* TIME =\s+(\S+)', content)
    errors = re.findall(r'NUMBER OF ERROR\s+MESSAGES ENCOUNTERED=\s+(\d+)', content)
    return dict(end_time=float(times[-1]) if times else None,
                errors=int(errors[-1]) if errors else None,
                complete='RUN COMPLETED' in content, logfile=logs[0].name)


def collect(root, job, h, force, key, label, time, step):
    directory = root / job
    if not (directory / f'{key}_time.txt').is_file():
        return None
    t = float((directory / f'{key}_time.txt').read_text())
    raw = last_solve(directory)
    if raw['end_time'] is None or raw['end_time'] < time or t != time or not raw['complete']:
        return None
    segments = read_pilot(directory, key)
    pairs = read_rows(directory / f'contact_ls{step}.csv')
    resultant = {int(index): [x for x in pairs if float(x['pair']) == index] for index in range(3, 6)}
    records = []
    ends = []
    for i in (1, 2, 3):
        lip = [item for item in segments if item.ring == i]
        minimum = min(lip, key=quadratic_minimum)
        peak = max(lip, key=lambda item: item.pressure)
        load = sum(item.pressure * item.area for item in lip)
        area = sum(item.area for item in lip)
        ends.append((lip[0].z0, lip[-1].z1))
        fpp = resultant[i+2]
        records.append(dict(case=job, wear_um=h, force_N=force, state=label, label=key, time=time,
                            ring=i, elements=len(lip), min_gap_um=quadratic_minimum(minimum),
                            area_weighted_contact_MPa=load / area, peak_element_contact_MPa=peak.pressure,
                            contact_force_integral_N=load,
                            gap_bottleneck_element=minimum.element, gap_bottleneck_element_z_mid_mm=minimum.zm,
                            max_FPRS_MPa=max(max(float(row['fprs_i']), float(row['fprs_j'])) for row in fpp),
                            positive_pressure_elements=sum(int(item.pressure > PRESSURE_EPS) for item in lip)))
    open_count = sum(row['min_gap_um'] > 0 and row['peak_element_contact_MPa'] <= PRESSURE_EPS
                     for row in records)
    contact_count = sum(row['min_gap_um'] <= 0 and row['peak_element_contact_MPa'] > PRESSURE_EPS
                        for row in records)
    # Positive axial clearance between consecutive packing profiles leaves the modeled shaft
    # path free to join the neighboring bands. The support and follower bores are checked
    # separately against their modeled r11.15 and r11.20 sections.
    left, right = (1000*(ends[j+1][0]-ends[j][1]) for j in range(2))
    connected = open_count == 3 and left >= -1e-4 and right >= -1e-4
    status = '贯通' if connected else ('阻断' if contact_count > 0 else '需复核')
    for row in records:
        row.update(R1_R2_axial_join_um=left, R2_R3_axial_join_um=right, path_status=status,
                   solver_error_count=raw['errors'], solver_time=raw['end_time'], logfile=raw['logfile'])
    loads = {}
    with (directory / f'loads_ls{step}.csv').open(encoding='ascii') as file:
        for item in csv.DictReader(file):
            loads[item['group'].strip()] = (float(item['mean_q_or_uy']), float(item['max_q_or_rf']), float(item['fy_or_count']))
    balance = None
    if all(key in loads for key in ('PRELOAD','R10_FOLL','R11_FOLL','GLAND')):
        resultant = loads['R10_FOLL'][1]+loads['R11_FOLL'][1]
        balance = dict(case=job, state=label, nominal_preload_N=force,
                       applied_preload_N=-loads['PRELOAD'][2], reaction_R10_R11_N=resultant,
                       reaction_minus_nominal_N=resultant-force, gland_mean_UY_mm=loads['GLAND'][0])
    return records, segments, balance


def plot_wear(rows, destination):
    cases = {'h21p75_nodal_fpp_fine', 'h21p875_nodal_fpp_fine', 'h22_nodal_fpp_fine'}
    comparison = [r for r in rows if r['case'] in cases and r['label']=='hold']
    fig, axes = plt.subplots(2, 1, figsize=(9.0, 6.3), sharex=True)
    fig.subplots_adjust(left=.13, right=.95, bottom=.11, top=.83, hspace=.23)
    fig.text(.13, .945, '首漏附近的径向间隙和接触压力', weight='bold', size=17)
    fig.text(.13,.895,'同一细网格   ·   静止满压 20 MPa   ·   碟簧 176.036 N',color='#425e70')
    for ring, color, marker in zip((1,2,3), COLORS, ('o','D','s')):
        rr=sorted((r for r in comparison if r['ring']==ring), key=lambda r:r['wear_um'])
        x=[r['wear_um'] for r in rr]
        axes[0].plot(x,[r['min_gap_um'] for r in rr],marker,ms=7,color=color,label=f'R{ring}')
        axes[1].plot(x,[r['area_weighted_contact_MPa'] for r in rr],marker,ms=7,color=color)
    axes[0].set_yscale('symlog',linthresh=.05)
    axes[0].axhline(0,lw=1,color='#657788',ls='--')
    axes[0].set_ylabel('最小径向间隙 (µm)')
    axes[0].legend(loc='upper left',frameon=False,ncol=3)
    axes[1].set_ylabel('整带接触压力 (MPa)')
    axes[1].set_xlabel('每道填料的单边径向磨损 (µm)')
    axes[1].set_xticks(sorted({r['wear_um'] for r in comparison}))
    for ax in axes:
        ax.set_xlim(21.69,22.06)
        ax.grid(which='major',axis='y',alpha=.22)
    fig.savefig(destination,dpi=190,facecolor='white')
    plt.close(fig)


def plot_lips(data, destination):
    fig, axes = plt.subplots(2, 1, figsize=(9.2, 5.5), sharex=True)
    fig.subplots_adjust(left=.115, right=.97, bottom=.12, top=.84, hspace=.20)
    fig.text(.115, .94, '补预紧后第三道内唇重新接触', weight='bold', size=17)
    fig.text(.115, .887, '三道等深磨损 22 µm   ·   入口 20 MPa   ·   回退阶段末和加力完成后', color='#425e70')
    for ax, job, col, label in [(axes[0], 'h22_nodal_fpp_fine', COLORS[2], '176.036 N'),
                                (axes[1], 'h22_reseal_230', COLORS[0], '230.241 N')]:
        phase = 'return' if job == 'h22_nodal_fpp_fine' else 'reseal'
        rows, segments, _ = data[(job, phase)]
        profile = nodes_from_segments(segments)
        for i in (2, 3):
            value = profile[i]
            ax.plot(value[:, 0], value[:, 1], color=col, lw=1.7)
            low, high = value[0, 0], value[-1, 0]
            ax.axvspan(low, high, color=col, alpha=.05)
            ax.text((low+high)/2, .87, f'R{i}', color='#486074', ha='center', transform=ax.get_xaxis_transform())
        ax.axhline(0, lw=1, color='#717c88', ls='--')
        ax.grid(axis='y', alpha=.18)
        ax.set_ylim(-.09, 1.06)
        ax.set_ylabel('径向间隙 (µm)')
        ax.text(.98, .91, label, color=col, ha='right', va='top', transform=ax.transAxes)
    axes[1].set_xlabel('轴向坐标 (mm)，向右至出口')
    fig.savefig(destination, dpi=190, facecolor='white')
    plt.close(fig)


def plot_forces(rows, destination, subtitle='22 µm 等深磨损   ·   20 MPa   ·   回退结束后分级增加等效轴向力'):
    fig, axes = plt.subplots(2, 1, figsize=(8.7, 5.8), sharex=True)
    fig.subplots_adjust(left=.13, bottom=.12, top=.85, right=.96, hspace=.22)
    fig.text(.13,.94,'碟簧预紧与第三道复封',weight='bold',size=17)
    fig.text(.13,.893,subtitle,color='#425e70')
    rr=sorted([r for r in rows if r['ring']==3],key=lambda r:r['force_N'])
    x=[r['force_N'] for r in rr]
    axes[0].plot(x,[r['min_gap_um'] for r in rr],'o-',lw=1.7,color=COLORS[0])
    axes[0].axhline(0,color='#657788',linestyle='--',lw=1)
    axes[0].set_ylabel('R3 最小间隙 (µm)')
    axes[1].plot(x,[r['area_weighted_contact_MPa'] for r in rr],'s-',lw=2,color=COLORS[2])
    axes[1].set_ylabel('R3 整带比压 (MPa)')
    axes[1].set_xlabel('四组碟簧等效总预紧力 (N)')
    for ax in axes:
        ax.grid(axis='y',alpha=.22)
    fig.savefig(destination,dpi=190,facecolor='white')
    plt.close(fig)


def flow_rows(case_root, fluent_root):
    records = []
    schedule=[(21.875,'h21p875','h21p875_nodal_fpp_fine'),(22,'h22','h22_nodal_fpp_fine'),
              (23,'h23','h23_nodal_fpp'),(24,'h24','h24_nodal_fpp')]
    for h, token, case in schedule:
        if not (fluent_root/f'wear{token[1:]}_4350_simple'/'result.dat.h5').exists():
            continue
        trace = read_pilot(case_root / case, 'hold')
        geometry_gap = min(map(quadratic_minimum,trace))
        for grade, rho in [('4350',1120),('4370',1140)]:
            job = fluent_root / f'wear{token[1:]}_{grade}_simple'
            content = (job / 'solve.trn').read_text(errors='replace')
            enter, leave = (float(re.findall(r'(?m)^[ \t]*'+name+r'[ \t]+([+-]?(?:\d+(?:\.\d*)?|\.\d+)[eE][+-]?\d+)[ \t]*$',content)[-1])
                            for name in ('cavity','external'))
            rel_error=abs(enter+leave)/abs(leave)
            if enter <= 0 or leave >= 0 or rel_error>1e-4 or not (job/'result.dat.h5').is_file():
                raise ValueError(f'Flux or Fluent data check failed for {job.name}')
            records.append(dict(wear_per_lip_um=h,grade=grade,gap_min_um=geometry_gap,
                                outward_static_fluent_ul_min=-leave*60e9/rho,
                                mass_flow_balance_relative=rel_error,
                                inlet_mass_flow_kg_s=enter,outlet_mass_flow_kg_s=leave,
                                solver_case=job.name))
    return records


def rotating_wall_case(fluent_root, wear, token, grade, density):
    job = fluent_root/f'wear{token}_{grade}_rotation_200rpm'
    datafile = job/'rotation_result.dat.h5'
    if not datafile.is_file():
        return None
    transcript=(job/'rotation_solve.trn').read_text(errors='replace')
    enter, leave = (float(re.findall(r'(?m)^[ \t]*'+label+r'[ \t]+([+-]?(?:\d+(?:\.\d*)?|\.\d+)[eE][+-]?\d+)[ \t]*$',transcript)[-1])
                    for label in ('cavity','external'))
    matches=re.findall(r'(?m)^[ \t]*shaft[ \t]+([\d.]+)[ \t]*$',transcript)
    wall=float(matches[-1])
    if abs(wall-.011*(200*2*3.141592653589793/60))>1e-7 or enter<=0 or leave>=0:
        raise ValueError('Unexpected rotating-wall boundary or flux sign')
    net=re.findall(r'(?m)^[ \t]*Net[ \t]+([+-]?[\d.]+[eE][+-]?\d+)[ \t]*$', transcript)
    imbalance=abs(float(net[-1]))/abs(leave)
    if imbalance>1e-4:
        raise ValueError('Rotating-wall mass balance did not close')
    return dict(wear_per_lip_um=wear, grade=grade, wall_rpm=200, wall_axial_velocity_m_s=0.,
                wall_circumferential_velocity_m_s=wall, outward_fluent_ul_min=-leave*60e9/density,
                nominal_pressure_difference_MPa=20, inlet_mass_flow_kg_s=enter,
                outlet_mass_flow_kg_s=leave, mass_flow_balance_relative=imbalance)


def plot_flow(rows, destination):
    fig, ax = plt.subplots(figsize=(9.2,4.8))
    fig.subplots_adjust(left=.13, right=.96, bottom=.15, top=.79)
    fig.text(.13,.94,'贯通后的静止漏胶量',weight='bold',size=17)
    fig.text(.13,.881,'Fluent 变形环隙   ·   20 → 0 MPa 表压   ·   40 °C   ·   壁面静止',color='#425e70')
    for j,(grade,symbol) in enumerate((('4350','o'),('4370','D'))):
        rr=[row for row in rows if row['grade']==grade]
        ax.semilogy([r['gap_min_um'] for r in rr],[r['outward_static_fluent_ul_min'] for r in rr],
                    marker=symbol,color=COLORS[j],lw=1.9,label=f'LSR {grade}')
    ax.grid(which='major',axis='y',alpha=.25)
    ax.set_xlabel('三道变形通路最窄径向间隙 (µm)')
    ax.set_ylabel('硅胶外流量 (µL/min)')
    ax.legend(frameon=False,loc='lower right')
    fig.savefig(destination,dpi=190,facecolor='white')
    plt.close(fig)


def main(project):
    engine = project/'01_工程'
    results = project/'04_结果'/'首漏与碟簧复封'
    charts = project/'03_图表'/'首漏与碟簧复封'
    cases = engine/'三阶段求解_20261209'
    results.mkdir(exist_ok=True)
    charts.mkdir(exist_ok=True)
    schedule = [(21.75,'h21p75_nodal_fpp_fine'),(21.875,'h21p875_nodal_fpp_fine'),
                (22,'h22_nodal_fpp_fine'),(23,'h23_nodal_fpp'),(24,'h24_nodal_fpp')]
    options = [(job,h,F0,key,*state) for h,job in schedule for key,state in PHASES.items()]
    options.append(('h22_reseal_230',22,F_MAX,'reseal','回退后加力',7,8))
    sweep_path=cases/'h22_force_sweep'/'force_plan.csv'
    if sweep_path.exists():
        for row in read_rows(sweep_path):
            options.append(('h22_force_sweep',22,float(row['nominal_preload_N']),row['state'],
                            '逐级加力',float(row['time_NA']),int(row['step'])))
    first_force_path=cases/'h21p875_hold_reseal'/'force_plan.csv'
    if first_force_path.exists():
        for row in read_rows(first_force_path):
            options.append(('h21p875_hold_reseal',21.875,float(row['nominal_preload_N']),row['state'],
                            '首漏档静止加力',float(row['time_NA']),int(row['step'])))
    for key, (phase,time,step) in PHASES.items():
        options.append(('h23_nodal_fpp_230',23,F_MAX,key,'230 N '+phase,time,step))
    for label,step,phase in [('after_feed',9,'补力后旋转进料'),('after_inject',10,'补力后推进注射'),
                             ('after_return',11,'补力后旋转回退')]:
        options.append(('h22_reseal_continuous',22,F_MAX,label,phase,step-1,step))
    data={}
    for args in options:
        record=collect(cases,*args)
        if record:
            data[(args[0],args[3])]=record
    contact=[row for trial in data.values() for row in trial[0]]
    balance=[trial[2] for trial in data.values() if trial[2]]
    detail=[dict(case=job, stage=key, **seg._asdict()) for (job,key), trial in data.items() for seg in trial[1]]
    flow=flow_rows(cases,engine/'Fluent_变形环隙')
    moving=[row for wear,token in [(21.875,'21p875'),(22,'22')]
            for grade,rho in [('4350',1120.),('4370',1140.)]
            for row in [rotating_wall_case(engine/'Fluent_变形环隙',wear,token,grade,rho)] if row is not None]
    if moving:
        csv_rows(results/'旋转壁面Fluent流量.csv',moving)
    csv_rows(results/'首漏与加力分道接触.csv',contact)
    csv_rows(results/'轴向载荷与压盖反力.csv',balance)
    csv_rows(results/'接触单元几何和压力.csv',detail)
    csv_rows(results/'变形通路Fluent静止流量.csv',flow)
    font_style()
    plot_lips(data,charts/'22微米加力前后内唇间隙.png')
    plot_wear(contact,charts/'首漏附近的间隙与径向接触压力.png')
    plot_flow(flow,charts/'最窄径向间隙与硅胶静止外流量.png')
    sweep=list(data[('h22_nodal_fpp_fine','return')][0])
    sweep.extend(row for (job,key), trial in data.items() if job=='h22_force_sweep' for row in trial[0])
    if len(sweep)==3:
        sweep.extend(data[('h22_reseal_230','reseal')][0])
    plot_forces(sweep,charts/'预紧力与第三道复封.png')
    first_case=[r for r in contact if r['case']=='h21p875_hold_reseal']
    if first_case:
        plot_forces(first_case,charts/'首个贯通磨损档_预紧力与R3复封.png',
                    '21.875 µm 等深磨损   ·   20 MPa   ·   静止满压后分级增加等效轴向力')
    report=dict(contact=contact, balance=balance, flow=flow, rotating_wall=moving)
    (results/'summary.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')


if __name__=='__main__':
    main(Path(sys.argv[1]))










