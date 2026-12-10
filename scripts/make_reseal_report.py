"""Create the review PDF from the verified MAPDL and Fluent summary."""
from pathlib import Path
from xml.sax.saxutils import escape
import json
import sys

from PIL import Image as PixelImage
from reportlab.lib.colors import HexColor, white
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import Image, PageBreak, Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle

project = Path(sys.argv[1])
paths = project / '05_说明'
data = json.loads((project/'04_结果'/'首漏与碟簧复封'/'summary.json').read_text(encoding='utf-8'))
charts = project/'03_图表'/'首漏与碟簧复封'
screens = project/'02_截图'
output = paths/'三道V型填料_几何首漏与碟簧复封_20261209.pdf'

for family, file in [('Yahei','msyh.ttc'),('YaheiBold','msyhbd.ttc')]:
    pdfmetrics.registerFont(TTFont(family, 'C:/Windows/Fonts/'+file, subfontIndex=0))
pdfmetrics.registerFontFamily('Yahei', normal='Yahei', bold='YaheiBold')
blue, teal, grey = map(HexColor, ('#17354c','#086b6d','#4e6574'))
page_w=A4[0]-92
doc=SimpleDocTemplate(str(output), pagesize=A4, leftMargin=46, rightMargin=46, topMargin=45,
                      bottomMargin=45, title='三道 V 型填料几何首漏与碟簧复封', author='有限元与流体分析')
body=[]
styles = {
    'title': ParagraphStyle('title', fontName='YaheiBold', fontSize=20, leading=29, textColor=blue, spaceAfter=5, wordWrap='CJK'),
    'sub': ParagraphStyle('sub', fontName='Yahei', fontSize=9.0, leading=14, textColor=teal, spaceAfter=13, wordWrap='CJK'),
    'h': ParagraphStyle('h', fontName='YaheiBold', fontSize=13, leading=19, textColor=blue, spaceBefore=8, spaceAfter=5, wordWrap='CJK'),
    'p': ParagraphStyle('p', fontName='Yahei', fontSize=9.5, leading=15, textColor=blue, spaceAfter=7, wordWrap='CJK'),
    'small': ParagraphStyle('small', fontName='Yahei', fontSize=8.3, leading=12.5, textColor=grey, spaceAfter=6, wordWrap='CJK'),
    'th': ParagraphStyle('th', fontName='YaheiBold', fontSize=8.1, leading=12, textColor=white, wordWrap='CJK'),
    'td': ParagraphStyle('td', fontName='Yahei', fontSize=8.2, leading=12, textColor=blue, wordWrap='CJK'),
}


def add(text, kind='p'):
    body.append(Paragraph(text, styles[kind]))


def header(title, subtitle):
    add(title,'title')
    add(subtitle,'sub')


def table(headers, rows, widths):
    cells = [[Paragraph(escape(h),styles['th']) for h in headers]]
    cells += [[Paragraph(escape(str(v)),styles['td']) for v in row] for row in rows]
    t=Table(cells, colWidths=[w*page_w for w in widths], repeatRows=1, hAlign='LEFT')
    t.setStyle(TableStyle([
        ('BACKGROUND',(0,0),(-1,0),blue),
        ('ROWBACKGROUNDS',(0,1),(-1,-1),[HexColor('#f1f7f8'),white]),
        ('LINEBELOW',(0,-1),(-1,-1),.65,HexColor('#b8c9ce')),
        ('VALIGN',(0,0),(-1,-1),'MIDDLE'),
        ('TOPPADDING',(0,0),(-1,-1),5),('BOTTOMPADDING',(0,0),(-1,-1),5),
        ('LEFTPADDING',(0,0),(-1,-1),7),('RIGHTPADDING',(0,0),(-1,-1),6),
    ]))
    body.extend([t,Spacer(1,8)])


def chart(path, max_h):
    with PixelImage.open(path) as source:
        x,y = source.size
    scale=min(page_w/x,max_h/y)
    body.extend([Image(str(path),width=x*scale,height=y*scale,hAlign='LEFT'),Spacer(1,4)])


def triple(items, field, places=3):
    return ' / '.join(f'{r[field]:.{places}f}' for r in items)


def get(case, label):
    return [r for r in data['contact'] if r['case']==case and r['label']==label]


def header_footer(canvas, _):
    canvas.saveState()
    canvas.setStrokeColor(HexColor('#bad0d4'))
    canvas.line(46,36,A4[0]-46,36)
    canvas.setFillColor(grey)
    canvas.setFont('Yahei',8)
    canvas.drawString(46,23,'A22 机筒尾端密封　/　2026-12-09')
    canvas.drawRightString(A4[0]-46,23,str(canvas.getPageNumber()))
    canvas.restoreState()


h0='h21p75_nodal_fpp_fine'
h1='h21p875_nodal_fpp_fine'
h2='h22_nodal_fpp_fine'
wear_cases = [(21.75,h0),(21.875,h1),(22,h2)]
sealed=[]
opened=[]
for h,case in wear_cases:
    points=[get(case,s) for s in ('hold','feed','inject','return')]
    if all(points):
        observed=[p[0]['path_status'] for p in points]
        if all(status=='阻断' for status in observed):
            sealed.append(h)
        if '贯通' in observed:
            opened.append(h)
lower=max(sealed)
upper=min(opened)
first_job=dict(wear_cases)[upper]
reference=get(first_job,'hold')
reseal=get('h22_reseal_230','reseal')
sweep=sorted([r for r in data['contact'] if r['case']=='h22_force_sweep' and r['ring']==3],key=lambda v:v['force_N'])
dynamic=[get('h22_reseal_continuous',s) for s in ('after_feed','after_inject','after_return')]
header('三道 V 型填料首漏与复封', 'MAPDL 与 Fluent 2025 R2　/　A22 密封子模型　/　2026 年 12 月 9 日')
add(f'<b>首个几何贯通区间为 ({lower:g}, {upper:g}] µm。</b> 该磨损量按三道填料各自的单边径向等深去除计。'
    f'在 {upper:g} µm、176.036 N 工况，静止满压时最窄处在 R3，间隙 {reference[2]["min_gap_um"]:.3f} µm，'
    '三道内唇与主轴的面积加权径向接触压力均为 0 MPa。几何通路在三个动作代表步末点也存在。')
add('工况与判据','h')
add('硅胶沿上游螺槽进入密封腔，再沿光轴与填料的界面向出口流动。计算用给定腔压表示螺槽供胶。接触模型取 Φ22 主轴、'
    '20 MPa 入口、0 MPa 出口表压、40 °C 参考等温、20 µm 单边过盈、176.036 N 初始等效轴向预紧和无轴向止挡。'
    'PTFE 采用代理双线性本构，E=700 MPa，ν=0.42，密度 2.10 g/cm³，接触摩擦因数 0.18。代理压缩屈服和切线模量分别为 10.683、235.12 MPa。进料时只转，注射时停转推进，回退时边转边退。'
    '结构求解使用代表性局部滑移，轴向幅值 0.10 mm。')
add('在变形后几何中检查三道内唇与主轴的连续正径向间隙及环间连通。'
    '开口处接触压力取零并计入面积加权。环带平均压力用来记录接触状态，20 MPa 是入口液体压力。')
add('同一细网格的磨损对照','h')
rows=[]
for h,case in wear_cases:
    for phase in ('hold','return'):
        r=get(case,phase)
        if r:
            rows.append((f'{h:g}',r[0]['state'],triple(r,'min_gap_um',4),
                         triple(r,'area_weighted_contact_MPa'),r[0]['path_status']))
table(('单边磨损 µm','代表步','最小径向间隙 µm\nR1 / R2 / R3','整带接触压力 MPa\nR1 / R2 / R3','轴侧通路'),
      rows,(.12,.17,.29,.29,.13))
add('负间隙表示罚接触算法微量重叠。22 µm 细网格 49,815 节点、17,649 单元，目标步均收敛，日志 0 个 ERROR。'
    '21.75 与 21.875 µm 细网格均经过迭代切步并到达 TIME=6，表中使用已收敛的结果步。','small')
add('这里的贯通是光滑轴对称模型下的判据。实际磨损不均、表面粗糙、偏心、剖分缝、止挡和材料数据会改变结果。','small')
chart(charts/'首漏附近的间隙与径向接触压力.png',190)
body.append(PageBreak())

header('补预紧后的通路变化', '固定 22 µm 等深磨损　/　回退末状态继续加载　/　入口维持 20 MPa')
add('把四组碟簧等效总轴向力从 176.036 N 提高到 230.241 N，增量 54.205 N。R1、R2 仍开口，'
    f'R3 重新形成接触带。R3 整带平均压力 {reseal[2]["area_weighted_contact_MPa"]:.4f} MPa，'
    f'单元平均峰值 {reseal[2]["peak_element_contact_MPa"]:.4f} MPa。'
    '压盖两侧锥面轴向接触反力合计约 230.400 N，与等效加载差约 0.159 N。')
chart(charts/'预紧力与第三道复封.png',225)
if sweep:
    open_force = [r['force_N'] for r in sweep if r['path_status']=='贯通']
    close_force = [r['force_N'] for r in sweep if r['path_status']=='阻断']
    if close_force:
        hi=min(close_force)
        lo=max([176.03634283]+[f for f in open_force if f<hi])
        add(f'分档加力首次检出 R3 阻断时，总力落在 ({lo:.3f}, {hi:.3f}] N，'
            f'相对 176.036 N 的增量为 ({lo-176.03634283:.3f}, {hi-176.03634283:.3f}] N。')
    if len(sweep)<9 or not close_force:
        add('分档算例仅使用已收敛并单独导出的载荷点。230.241 N 直接加载的复封状态可独立复查。','small')
else:
    add('230.241 N 是已验证的等效复封档。最小复封总力有待分档算例收窄。','small')
if any(dynamic):
    rows=[(r[0]['state'], triple(r,'min_gap_um',4),
           f'{r[2]["area_weighted_contact_MPa"]:.4f}', r[0]['path_status']) for r in dynamic if r]
    table(('加力后代表步','最小径向间隙 µm，R1 / R2 / R3','R3 整带 MPa','通路'),rows,(.30,.35,.21,.14))
else:
    add('保持同一磨损档与等效力的下一轮动作验证，当前归档仅给出回退后的复封结果。','small')
first = sorted([r for r in data['contact'] if r['case']=='h21p875_hold_reseal' and r['ring']==3],key=lambda v:v['force_N'])
if first:
    closed=[r for r in first if r['path_status']=='阻断']
    if closed:
        top=closed[0]
        bottom=max([176.03634283]+[r['force_N'] for r in first if r['force_N']<top['force_N'] and r['path_status']=='贯通'])
        add(f'首个贯通档 21.875 µm 也从静止满压状态加力。总预紧力最小复封区间为 ({bottom:.3f}, {top["force_N"]:.3f}] N，'
            f'相当于补加 ({bottom-176.03634283:.3f}, {top["force_N"]-176.03634283:.3f}] N。'
            f'该档 R3 整带接触压力为 {top["area_weighted_contact_MPa"]:.4f} MPa。','small')
    else:
        add('21.875 µm 首漏档目前完成的加力点均保留轴侧通路。','small')
else:
    add('21.875 µm 首漏档的补力下限需由该档自身的载荷历史确定。上表的复封数据是 22 µm 磨损校核。','small')
add('230.241 N 来源于四组碟簧约 0.20 mm 的名义加载点。实际碟簧的有效增量受装配压缩量、后座和止挡限制。'
    '等效面载直接输入总力，压盖位移与弹簧行程之间仍缺实装对应关系。微米以下的开口和罚接触重叠需要实测表面与装配验证。','small')
body.append(PageBreak())

header('形成通路后的硅胶外流', 'Fluent 变形环隙　/　充分充液　/　静止壁面　/　40 °C')
chart(charts/'最窄径向间隙与硅胶静止外流量.png',220)
flow=data['flow']
rows=[]
for h in sorted({v['wear_per_lip_um'] for v in flow}):
    a,b=[r for r in flow if r['wear_per_lip_um']==h]
    rows.append((h,f'{a["gap_min_um"]:.4f}',f'{a["outward_static_fluent_ul_min"]:.7g}',
                 f'{b["outward_static_fluent_ul_min"]:.7g}'))
table(('磨损 µm','瓶颈间隙 µm','4350 流量 µL/min','4370 流量 µL/min'),rows,(.17,.25,.29,.29))
add('Fluent 将结构变形后的通路作为固定流体域，硅胶使用公开 4350 和 4370 剪切变稀模型。'
    '首个贯通档对应极小的静止外流。以 0.1 µL/min 作为额外观察线时，15 mm 等宽环隙的参考等效间隙分别为 4.22 和 5.05 µm，当前静止变形通路各档均低于该流量。注射和旋转回退的满膜近似出现不合理绝对压力，整周期实际净漏量尚待带自由液面或气体回吸的模型。')
if data.get('rotating_wall'):
    flow_by_wear={}
    for record in data['rotating_wall']:
        flow_by_wear.setdefault(record['wear_per_lip_um'],[]).append(record)
    parts=[]
    for wear, records in sorted(flow_by_wear.items()):
        numbers=' / '.join(f'{r["outward_fluent_ul_min"]:.4f}' for r in records)
        parts.append(f'{wear:g} µm 为 {numbers} µL/min')
    add('纯旋转进料对照取 200 rpm、零轴向壁速，4350 / 4370 的外流量分别为'+
        '，'.join(parts)+'。轴面圆周速度 0.23038 m/s 已核验。'
        '最窄处剪切率达每秒百万量级，超出公开流变试验范围，且入口有局部回流。'
        '旋转流量对应给定压差、充分充液与流变外推的工况。','small')
add('20 MPa 流体渗透首先施于 R1 入口。将静止流体模型压力沿下游 R2/R3 回施后，'
    '末收敛标签 TIME=3.89289，目标 TIME=4，末段单元 3341 畸变。下游压力反馈尚未闭环。'
    'R2/R3 压力回施过程中压盖累计轴向位移约 0.670 mm，实装行程需要复核。','small')
candidate=get('h23_nodal_fpp_230','return')
if candidate:
    add(f'另算 23 µm、直接预紧 230.241 N，回退末点仍贯通，最窄处 {candidate[2]["min_gap_um"]:.3f} µm。'
        '该算例从磨损轮廓重新装配，可用于比较碟簧力上限下的磨损敏感性。','small')
add('逐次寿命须用本机摩擦副磨损系数及滑移轨迹更新三道轮廓，再用实装碟簧力–位移和止挡重复补力。'
    '报告给出几何首漏、相应径向接触压力和复封载荷区间。第二次漏胶磨损点和最终报废循环数有待真实磨损和装配数据。','small')
add('方法来源　<a href="https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/ans_ctec/ctecfluidpress.html" color="#086b6d">ANSYS 接触渗透压力指南</a>　'
    '<a href="https://doi.org/10.1007/s00170-017-0425-8" color="#086b6d">Ou 等的液态硅胶流变研究</a>','small')
body.append(PageBreak())

header('ANSYS 实际界面与复查文件', '结构网格　/　230.241 N 工况的第三道内唇接触')
chart(screens/'20_ANSYS界面_22微米三道填料网格.jpg',220)
add('三道密封子模型的细网格。<b>截图 20。</b>','small')
chart(screens/'18_ANSYS界面_22微米_复封后R3接触压力.jpg',220)
add('R3 的 CONT:PRES 单元结果图。标注 SMX 0.235573 MPa 为云图显示峰值，整带加权值与单元平均峰值见第 2 页。<b>截图 18。</b>','small')
add('项目 E 盘归档含 MAPDL 输入 .inp、数据库 .db、结果 .rst、日志 .out 和节点导出，'
    '以及 Fluent .cas.h5、.dat.h5、求解脚本与逐道数据。见项目目录的《先读_结果与复算》。','small')

doc.build(body,onFirstPage=header_footer,onLaterPages=header_footer)











