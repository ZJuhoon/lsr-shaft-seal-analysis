"""Generate a Mechanical APDL FE model of fully developed annular flow."""
from pathlib import Path
from leak_physics import (
    GAPS_UM, MATERIALS, PRESSURE_GRADIENT, RADIUS_M, SHEAR_VISCOSITY_FLOOR,
    carreau_constants,
)


def model(gap_um, seal_grade, n):
    gap = gap_um * 1e-6
    material = MATERIALS[seal_grade]
    viscosity, lam = carreau_constants(material)
    radius = RADIUS_M / gap
    speed = PRESSURE_GRADIENT * gap * gap / viscosity
    shear_factor = lam * speed / gap
    case_name = f'LSR{seal_grade}_h{gap_um:g}_r{n}'.replace('.', 'p')
    lines = f'''/CLEAR,NOSTART
/FILNAME,{case_name},1
/TITLE,LSR {seal_grade} annular slit h = {gap_um:g} micrometre   |   Axial velocity analogue
/PREP7
ET,1,55
KEYOPT,1,3,1
TYPE,1
nr={n}
rad={radius:.16e}
dx=1/nr
etaMin={SHEAR_VISCOSITY_FLOOR / viscosity:.16e}
shearFac={shear_factor:.16e}
carShape={material.a}
carExp={(material.n - 1.0) / material.a:.16e}
*DIM,visc,ARRAY,nr
*DIM,etaNext,ARRAY,nr
*DIM,v0,ARRAY,nr+1
*DIM,v1,ARRAY,nr+1
*DO,k,1,nr+1
  rr=rad+(k-1)*dx
  N,k,rr,0,0
  N,k+nr+1,rr,12*dx,0
*ENDDO
*DO,k,1,nr
  visc(k)=1
  MP,KXX,k,visc(k)
  MAT,k
  E,k,k+1,k+nr+2,k+nr+1
*ENDDO
D,1,TEMP,0
D,nr+1,TEMP,0
D,nr+2,TEMP,0
D,2*(nr+1),TEMP,0
BFE,ALL,HGEN,1,1,1,1,1
iterDone=0
maxChange=1
velChange=1
FINISH
*DO,it,1,180
  /SOLU
  ANTYPE,STATIC,NEW
  EQSLV,SPARSE
  OUTRES,ALL,LAST
  /NOPR
  SOLVE
  FINISH
  /POST1
  SET,LAST
  *DO,k,1,nr+1
    *GET,v1(k),NODE,k,TEMP
  *ENDDO
  FINISH
  /PREP7
  velChange=0
  maxChange=0
  *DO,k,1,nr+1
    vDiff=ABS(v1(k)-v0(k))
    velChange=MAX(velChange,vDiff)
    v0(k)=v1(k)
  *ENDDO
  *DO,k,1,nr
    rate=ABS(v1(k+1)-v1(k))/dx
    newEta=etaMin+(1-etaMin)*(1+(shearFac*rate)**carShape)**carExp
    relDiff=ABS(newEta/visc(k)-1)
    maxChange=MAX(maxChange,relDiff)
    etaNext(k)=newEta
  *ENDDO
  iterDone=it
  *IF,maxChange,LT,2.0E-8,THEN
    FINISH
    *EXIT
  *ENDIF
  *DO,k,1,nr
    visc(k)=etaNext(k)
    MP,KXX,k,visc(k)
  *ENDDO
  FINISH
*ENDDO
/GOPR
/POST1
SET,LAST
*CFOPEN,{case_name},csv
*VWRITE,nr,iterDone,maxChange,velChange
(F6.0,',',F6.0,',',E18.10,',',E18.10)
*DO,k,1,nr+1
  rr=(k-1)*dx
  n2=k+nr+1
  *GET,upper,NODE,n2,TEMP
  *VLEN,1
  *VWRITE,k,rr,v1(k),upper
  (F6.0,',',E18.10,',',E18.10,',',E18.10)
*ENDDO
*CFCLOS
FINISH'''.splitlines()
    if gap_um == 5.0 and n == 64:
        lines.extend(['/PREP7', 'SAVE', 'FINISH'])
    return '\n'.join(lines)


if __name__ == '__main__':
    cases = [('4350', 5, 32), ('4350', 5, 64), ('4350', 5, 128), ('4350', 4.224, 64), ('4370', 5.050, 64)]
    cases.extend((grade, gap, 64) for gap in GAPS_UM for grade in MATERIALS if (grade, gap) != ('4350', 5))
    sections = ['/BATCH'] + [model(gap, grade, n) for grade, gap, n in cases] + ['/EXIT,NOSAVE']
    Path('annular_flow.inp').write_text('\n'.join(sections) + '\n', encoding='ascii')