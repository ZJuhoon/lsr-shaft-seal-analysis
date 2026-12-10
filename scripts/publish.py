"""Build data tables and publication figures from the STEP, MAPDL and film results."""
import argparse
import math
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import MaxNLocator
import numpy as np

from leak_physics import flow_for_slit
from phase_flow import (CIRCUMFERENCE, FEED_TIME, Film, LIP_LENGTH, MATERIALS,
                        OMEGA, PHASES, PRESSURE, Phase, RPM, SCREW_ANGLE,
                        SCREW_AXIAL_LENGTH, SCREW_DEPTH, SCREW_LENGTH, SCREW_WIDTH,
                        SPEED, STROKE, motion_rows)
from post_contact import archive_results, csv_rows, nodes_from_segments


TONES = ('#007c78', '#ad4131', '#254d94')
NAVY = '#142b49'
MUTED = '#456079'
HOLD = Phase('hold', 0, 0, 0)
NAMES = {'hold': '静止', 'feed': '旋转进料', 'injection': '推进注射', 'return': '旋转回退',
         'reverse_return': '反转回退'}
DASH = {'4350': '-', '4370': '--'}
GAPS = np.unique(np.r_[np.geomspace(.2, 15, 36), [.2, .5, 1, 1.5, 2, 3, 4, 5, 6, 8, 10, 12, 15]])


def setup_plots():
    font = Path('C:/Windows/Fonts/msyh.ttc')
    if font.exists():
        font_manager.fontManager.addfont(str(font))
        matplotlib.rcParams['font.family'] = font_manager.FontProperties(fname=str(font)).get_name()
    matplotlib.rcParams.update({'axes.unicode_minus': False, 'axes.spines.top': False,
                                'axes.spines.right': False, 'axes.labelcolor': NAVY,
                                'axes.edgecolor': '#bac8d5', 'xtick.color': MUTED,
                                'ytick.color': MUTED, 'text.color': NAVY,
                                'font.size': 11, 'figure.dpi': 155, 'savefig.dpi': 200})


def panel(ax):
    ax.set_axisbelow(True)
    ax.grid(True, color='#e1e8ee', linewidth=.75)


def title(fig, text, caption):
    fig.suptitle(text, x=.075, y=.98, ha='left', fontsize=20, fontweight='bold', color=NAVY)
    fig.text(.076, .918, caption, ha='left', color=MUTED, fontsize=11)


def save(fig, path):
    fig.savefig(str(path), bbox_inches='tight', pad_inches=.17, facecolor='white')
    plt.close(fig)


def moving_figures(graphics, table):
    rows = motion_rows()
    csv_rows(table / '三阶段运动参数.csv', rows)
    scenarios = []
    for volume_rate in (2.5, 38/FEED_TIME, 10):
        for speed in (0.05, 0.10):
            for rpm in (100., 200.):
                motion = motion_rows(feed_time=38/volume_rate, feed_rpm=rpm,
                                     injection_speed=speed, return_rpm=rpm, return_speed=speed)
                scenarios.append(dict(metering_rate_cm3_s=volume_rate, stroke_mm=STROKE*1000,
                                      assumed_axial_speed_mm_s=speed*1000,
                                      assumed_feed_return_rpm=rpm, feed_s=38/volume_rate,
                                      total_movement_duration_s=sum(item['duration_s'] for item in motion),
                                      sliding_m_per_cycle=sum(item['sliding_m'] for item in motion)))
    csv_rows(table / '滑移量敏感性.csv', scenarios)
    positions = [0.0]
    positions.extend(np.cumsum([r['duration_s'] for r in rows]))
    fig, axes = plt.subplots(2, 1, figsize=(11.8, 6.4), sharex=True)
    title(fig, '主轴三阶段循环', 'Φ22 光轴 | 38 cm³ 理论最大排量 | STEP 位置取推进终点')
    stroke = STROKE * 1e3
    for index, row in enumerate(rows):
        a, b = positions[index:index+2]
        for ax in axes:
            ax.axvspan(a, b, color=TONES[index], alpha=.062, lw=0)
        axes[0].text((a+b)*.5, 117, NAMES[row['phase']], ha='center', color=TONES[index], fontweight='bold')
        axes[1].plot([a,b], [row['rotation_rpm']]*2, color=TONES[index], lw=3.0)
    axes[0].plot(positions, [stroke, stroke, 0., stroke], lw=2.6, color=NAVY, marker='o', ms=4)
    axes[0].set(ylabel='轴向位置 (mm)', ylim=(-12, 132), yticks=[0, 50, 100])
    axes[1].set(ylabel='转速大小 (rpm)', xlabel='动作时间 (s)', ylim=(-20, 225), yticks=[0,100,200], xlim=(0,9.18))
    axes[1].set_xticks(positions)
    axes[1].set_xticklabels([f'{x:.2f}' for x in positions])
    for ax in axes:
        panel(ax)
    fig.subplots_adjust(left=.084, right=.965, bottom=.148, top=.84, hspace=.15)
    fig.text(.084, .034, '参考工况为进料 7 s、进料与回退 200 rpm、注射与回退 100 mm/s。'
             f' 滑移合计 {sum(r["sliding_m"] for r in rows):.3f} m/循环。', color=MUTED, fontsize=10.3)
    save(fig, graphics / '01_主轴三阶段运动.png')
    return rows


def gap_figures(graphics, table):
    rows, averages, verification = [], [], []
    for grade in MATERIALS:
        film = Film(grade)
        high = Film(grade, 96)
        for gap in GAPS:
            flows = {}
            for phase in (HOLD, *PHASES):
                flow, stress, shear = film.uniform(gap, phase)
                flows[phase.name] = flow
                rows.append(dict(grade=grade, phase=phase.name, uniform_gap_um=gap, signed_flow_ul_min=flow,
                                 positive_outward_flow_ul_min=max(flow, 0), max_shear_s_1=shear,
                                 inner_wall_shear_kPa=np.linalg.norm(stress[0])*.001))
            cycle_time = sum(phase.duration for phase in PHASES)
            net = sum(flows[phase.name] * phase.duration for phase in PHASES) / cycle_time
            gross = sum(max(flows[phase.name], 0) * phase.duration for phase in PHASES) / cycle_time
            averages.append(dict(grade=grade, uniform_gap_um=gap, filled_cycle_duration_s=cycle_time,
                                 mean_net_flow_ul_min=net, mean_outward_only_ul_min=gross,
                                 net_per_cycle_ul=net*cycle_time/60, outward_only_per_cycle_ul=gross*cycle_time/60))
        for gap in (1,2,5,10,15):
            for phase in (HOLD, *PHASES):
                q48 = film.uniform(gap,phase)[0]
                q96 = high.uniform(gap,phase)[0]
                benchmark = flow_for_slit(gap, MATERIALS[grade]) if phase == HOLD else ''
                qseries, pseries, _ = high.series(np.full(12,gap*1e-6), np.full(12,LIP_LENGTH/12), phase)
                verification.append(dict(grade=grade, gap_um=gap, phase=phase.name,
                                         flow48_ul_min=q48, flow96_ul_min=q96,
                                         q48_q96_relative=abs(q48-q96)/abs(q96),
                                         stationary_integral_ul_min=benchmark, series_ul_min=qseries,
                                         qseries_uniform_relative=abs(qseries-q96)/abs(q96),
                                         outlet_pressure_residual_pa=abs(pseries[-1])))
    csv_rows(table / '各阶段漏量与间隙.csv', rows)
    csv_rows(table / '充满间隙的循环平均流量.csv', averages)
    csv_rows(table / '流体计算校验.csv', verification)
    fig, axes = plt.subplots(1,2, figsize=(12.2,6.3))
    title(fig, '润湿环隙的间隙与流量', '硅胶 40 °C | 压差 20 MPa | Φ22 光轴 | 15 mm 等宽环隙 | 两种公开流变材料')
    colors = {'hold':'#667789','feed':TONES[0],'injection':TONES[1],'return':TONES[2]}
    for grade in MATERIALS:
        for phase in (HOLD, *PHASES):
            selected = [r for r in rows if r['grade'] == grade and r['phase'] == phase.name]
            x, y = [r['uniform_gap_um'] for r in selected], [r['signed_flow_ul_min'] for r in selected]
            label = NAMES[phase.name] if grade == '4350' else None
            ax = axes[0] if phase.name in ('hold','feed') else axes[1]
            ax.plot(x, y, linestyle=DASH[grade], lw=2.1, color=colors[phase.name], label=label)
    axes[0].axhline(.1, color='#9e794c', lw=1.2, ls=':', label='0.1 µL/min 观察线')
    axes[0].set(yscale='log', xscale='log', ylabel='向外流量 (µL/min)', title='静止与旋转进料')
    axes[0].set_xticks([.2,.5,1,2,5,10,15])
    axes[0].set_xticklabels(['0.2','0.5','1','2','5','10','15'])
    axes[1].axhline(0, color='#72879a', lw=1.0)
    axes[1].set(ylabel='有符号流量 (µL/min)', title='推进注射与旋转回退')
    for ax in axes:
        ax.set_xlabel('假设全程贯通的径向间隙 (µm)')
        ax.legend(loc='best', frameon=False, fontsize=9.5)
        panel(ax)
    fig.subplots_adjust(left=.083, right=.96, top=.82, bottom=.15, wspace=.28)
    fig.text(.084,.04,'实线 Silbione 4350。虚线 Silbione 4370。负值为充满液膜边界下朝高压腔的回输。'
             '纵轴量程不同。', fontsize=10.2, color=MUTED)
    save(fig, graphics / '02_分阶段漏胶量与间隙.png')
    return rows, averages, verification


def contact_figures(graphics, table, reference, contact):
    fig, axes = plt.subplots(1,2, figsize=(12.0,6.3))
    title(fig, '三道唇口中 R1 仍有入口接触', '20 MPa 实体面压 | 碟簧 176.036 N | MAPDL 静止参考 | 三道内唇等深磨损')
    for ring in (1,2,3):
        selected = [row for row in contact if row['ring'] == ring and row['wear_um'] >= 20]
        axes[0].plot([row['wear_um'] for row in selected], [row['gap_min_um'] for row in selected],
                     color=TONES[ring-1], label=f'R{ring}', marker='o', ms=3.4, lw=2.0)
        axes[1].plot([row['wear_um'] for row in selected], [row['band_mean_pn_mpa'] for row in selected],
                     color=TONES[ring-1], label=f'R{ring}', marker='o', ms=3.4,
                     ls='--' if ring==3 else '-', lw=2.0)
    axes[0].axhline(0, color='#657c8f', lw=1.0)
    axes[0].set_ylabel('变形后最小径向间隙 (µm)')
    axes[1].set_ylabel('整带面积加权径向接触压力 (MPa)')
    for ax in axes:
        ax.set_xlabel('各道内唇径向磨损量 (µm)')
        ax.xaxis.set_major_locator(MaxNLocator(integer=True))
        ax.legend(loc='best', frameon=False)
        panel(ax)
    fig.subplots_adjust(left=.095, right=.97, top=.84, bottom=.159, wspace=.32)
    fig.text(.095,.045, '负间隙为罚接触算法输出的数值重叠。R1 在 30 µm 时仍有承载单元，整带均压 0.564 MPa。',
             color=MUTED, fontsize=10.2)
    save(fig, graphics / '03_磨损与三道最窄间隙及接触压力.png')

    profiles = nodes_from_segments(reference[30])
    r1 = profiles[1]
    fig, axes = plt.subplots(2,1,figsize=(11.9,7.6), gridspec_kw={'height_ratios':[1,1]})
    title(fig,'30 µm 磨损态的入口接触与间隙','MAPDL 静止参考 | 两侧节点采用变形后坐标 | 正轴向为沿轴侧通往出口')
    for ring,p in profiles.items():
        axes[0].plot(*p.T, color=TONES[ring-1], lw=2.1, label=f'R{ring}')
    axes[0].plot(r1[:12,0], r1[:12,1], color=TONES[0], marker='.', ls='None', ms=3)
    axes[0].axhline(0, color='#657c8f', lw=1.)
    axes[0].set(ylabel='间隙 (µm)', xlabel='变形后轴向坐标 (mm)')
    axes[0].legend(frameon=False, ncol=3, loc='lower right')
    selected = [item for item in reference[30] if item.ring == 1 and item.z0 < r1[10,0]]
    axi = axes[1].twinx()
    axes[1].plot(r1[:12,0], r1[:12,1], 'o-', lw=2, ms=3.6, color=TONES[0], label='间隙')
    axi.bar([item.zm for item in selected], [item.pressure for item in selected],
            width=[item.z1-item.z0 for item in selected], color='#b24b36', alpha=.26, align='center')
    axes[1].axhline(0, color='#657c8f', lw=1.)
    axes[1].set(xlabel='R1 入口附近的轴向坐标 (mm)', ylabel='局部间隙 (µm)',
                xlim=(r1[0,0]-.02,r1[11,0]+.02))
    axi.set_ylabel('单元平均接触压力 (MPa)', color='#ad4131')
    axi.spines['right'].set_visible(True)
    axi.tick_params(colors='#ad4131')
    for ax in axes:
        panel(ax)
    fig.subplots_adjust(top=.84,bottom=.121,left=.085,right=.90,hspace=.38)
    fig.text(.086,.037,'下图红色为接触单元平均压力。局部间隙由填料内唇与主轴变形后的径向坐标相减。',
             color=MUTED, fontsize=10.1)
    save(fig, graphics / '04_R1入口接触放大.png')
    return profiles


def groove_figure(graphics,table):
    rows, zero = [], []
    reverse = PHASES[-1]._replace(name='reverse_return', omega=OMEGA)
    for grade in MATERIALS:
        film = Film(grade)
        for phase in (*PHASES,reverse):
            for head in np.linspace(-2,12,29):
                result = film.groove(phase, head*1e6)
                rows.append(dict(grade=grade, phase=phase.name, cavity_minus_supply_mpa=head,
                                 axial_channel_length_mm=SCREW_AXIAL_LENGTH*1000,
                                 unwrapped_channel_length_mm=SCREW_LENGTH*1000,
                                 channel_depth_mm=SCREW_DEPTH*1000, channel_width_mm=SCREW_WIDTH*1000,
                                 helix_angle_deg=math.degrees(SCREW_ANGLE), **result))
            lo,hi = -30.,30.
            for _ in range(37):
                mid = .5*(lo+hi)
                if film.groove(phase,mid*1e6)['groove_flow_ml_s'] > 0:
                    lo=mid
                else:
                    hi=mid
            unpressurized_flow = film.groove(phase,0)['groove_flow_ml_s']
            zero.append(dict(grade=grade, phase=phase.name, shutoff_differential_mpa=.5*(lo+hi),
                             flow_at_equal_end_pressures_ml_s=unpressurized_flow,
                             time_to_meter_38_cm3_at_equal_pressure_s=(38/unpressurized_flow if phase.name=='feed' else '')))
    csv_rows(table / '螺槽输胶与两端压差.csv', rows)
    csv_rows(table / '螺槽零流量压差.csv',zero)
    fig, axes = plt.subplots(1,2,figsize=(12.2,6.2))
    title(fig,'螺旋槽输胶随运动阶段改变','STEP 展开槽深 2.50 mm | 导程 28.00 mm | 展开长度 0.822 m | 流量以主轴为参考')
    for grade in MATERIALS:
        for i,phase in enumerate(PHASES):
            selected=[r for r in rows if r['grade']==grade and r['phase']==phase.name]
            axes[0].plot([r['cavity_minus_supply_mpa'] for r in selected],
                         [r['groove_flow_ml_s'] for r in selected],
                         color=TONES[i],ls=DASH[grade],lw=2,label=NAMES[phase.name] if grade=='4350' else None)
        for phase,color in (('return',TONES[2]),('reverse_return','#975890')):
            selected=[r for r in rows if r['grade']==grade and r['phase']==phase]
            axes[1].plot([r['cavity_minus_supply_mpa'] for r in selected],
                         [r['groove_flow_ml_s'] for r in selected],color=color,ls=DASH[grade],lw=2,
                         label=('同向旋转回退' if phase=='return' else '反向旋转回退') if grade=='4350' else None)
    for ax in axes:
        ax.axhline(0,color='#697d91',lw=1.0)
        ax.set(xlabel='密封腔端压力减去供胶端压力 (MPa)',ylabel='向密封腔输胶流量 (mL/s)')
        ax.legend(frameon=False,loc='best',fontsize=9.4)
        panel(ax)
    fig.subplots_adjust(left=.091,right=.97,top=.841,bottom=.151,wspace=.29)
    fig.text(.091,.033,'实线 Silbione 4350。虚线 Silbione 4370。以零跨槽净流量近似槽侧壁约束。',color=MUTED,fontsize=10.2)
    save(fig,graphics/'05_螺槽输胶与压差.png')
    return zero


def joined_gap(profiles, opening_um):
    """Replace only the R1 constriction by a hypothetical positive flow opening."""
    axis = np.unique(np.concatenate([p[:,0] for p in profiles.values()]))
    z = (axis[1:] + axis[:-1])*.5
    bounds = np.full((3,len(z)),np.inf)
    for ring,p in profiles.items():
        covers = (z >= p[0,0]) & (z <= p[-1,0])
        heights = np.interp(z[covers], p[:,0], p[:,1])
        if ring == 1:
            heights = np.maximum(heights, opening_um)
        bounds[ring-1,covers] = heights
    effective = np.min(bounds,axis=0)
    if np.any(~np.isfinite(effective)):
        raise ValueError('No measured shaft gap coverage between adjacent seals')
    return axis, effective*1e-6, np.diff(axis)*1e-3


def conditional_cases(profiles, destination):
    results=[]
    for grade in MATERIALS:
        film=Film(grade,32)
        for opening in (.5,1,2,3,5):
            axis,gap,dz=joined_gap(profiles,opening)
            for phase in (HOLD,*PHASES):
                flow, pressure, shear = film.series(gap,dz,phase)
                results.append(dict(grade=grade,phase=phase.name,assumed_R1_minimum_opening_um=opening,
                                    evaluated_minimum_gap_um=np.min(gap)*1e6,
                                    nominal_contact_wear_um=30,signed_flow_ul_min=flow,
                                    p_min_mpa=min(pressure)*1e-6,p_max_mpa=max(pressure)*1e-6,
                                    invalid_flooded_p_below_vacuum=min(pressure)<-101325,
                                    max_shear_s_1=shear))
    csv_rows(destination/'假定R1打开后非均匀环隙流量.csv',results)
    return results


if __name__ == '__main__':
    root = Path(__file__).resolve().parent
    shipped = root.parent / '接触导出原始数据'
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive', type=Path, default=shipped)
    parser.add_argument('--pilots', type=Path, default=shipped)
    parser.add_argument('--output', type=Path, default=root / 'recomputed')
    args = parser.parse_args()
    tables, charts = args.output / '04_结果', args.output / '03_图表'
    tables.mkdir(parents=True, exist_ok=True)
    charts.mkdir(parents=True, exist_ok=True)
    setup_plots()
    reference,contact,pilots=archive_results(args.archive, tables, args.pilots)
    moving=moving_figures(charts,tables)
    flows,averages,verification=gap_figures(charts,tables)
    profiles=contact_figures(charts,tables,reference,contact)
    groove=groove_figure(charts,tables)
    conditional=conditional_cases(profiles,tables)
    for row in [*moving, *(e for e in flows if e['uniform_gap_um']==2),
                *(e for e in averages if e['uniform_gap_um']==2),
                *(e for e in groove if e['phase']=='feed'),
                *(e for e in conditional if e['assumed_R1_minimum_opening_um']==2)]:
        print(row)
