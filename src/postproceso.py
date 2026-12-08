"""Postproceso de registros reales, sin sustituir fallos por referencias."""
import argparse,csv,json
from pathlib import Path
import matplotlib.pyplot as plt
from referencia import referencia
from malla_2d import crear_malla,fuerzas_superiores
ROOT=Path(__file__).resolve().parents[1]
KEYS=['u_c_mm','RAy_N','RBy_N','sx_m_MPa','sx_c_MPa']
UNITS=['mm','N','N','MPa','MPa']
def read(path):
    return [r for r in csv.DictReader(open(path,encoding='utf-8')) if r['estado']=='ok']
def main():
    a=argparse.ArgumentParser();a.add_argument('--conv',required=True);a.add_argument('--apdl',required=True);a.add_argument('--param');args=a.parse_args()
    p=json.loads((ROOT/'datos/modelo.json').read_text()); c=read(args.conv); s=read(args.param) if args.param else []; ap=json.load(open(args.apdl)); rows=[]
    def check(case,test,v,ref,tol,unit,note='',relative=True):
        error=100*abs(v-ref)/abs(ref) if relative and abs(ref)>1e-9 else abs(v-ref)
        rows.append(dict(caso=case,prueba=test,valor=v,referencia=ref,tolerancia=tol,unidad=unit,cumple=('sin umbral' if tol is None else str(error<=tol)),observacion=f'{note}; error={error:.8g}; '+('%' if relative and abs(ref)>1e-9 else 'absoluto')))
    for r in c+s:
        q,ec=float(r['q_N_mm']),float(r['Ec_MPa']); L=p['L_mm']; name=r['caso']; m=crear_malla(*(int(r[k]) for k in ['nx','nym','nyc']))
        check(name,'carga nodal',sum(f for _,f in fuerzas_superiores(m,q)),-q*L,0.1,'N')
        check(name,'equilibrio',float(r['RAy_N'])+float(r['RBy_N']),q*L,0.1,'N')
        ref=referencia(p,q,ec);ref['u_c_mm']=-ref['flecha_mm']
        for k,u in zip(KEYS,UNITS):check(name,'Euler-Bernoulli '+k,float(r[k]),ref[k],None,u,'referencia analitica')
    by={r['malla']:r for r in c}
    if 'M1' in by:
        for k,j,u in zip(KEYS,['UMID','RAY','RBY','SXM','SXC'],UNITS):check('M1','equivalencia '+k,float(by['M1'][k]),float(ap[j]),0.01,u,'0.01% o absoluto cerca de cero')
    for old,new in [('M1','M2'),('M2','M3')]:
        if old in by and new in by:
            for k,u,t in [('u_c_mm','mm',2),('sx_m_MPa','MPa',5),('sx_c_MPa','MPa',5)]:check(old+'-'+new,k,float(by[old][k]),float(by[new][k]),t,u)
    for r in s:
        base=next((x for x in s if x['Ec_MPa']==r['Ec_MPa'] and float(x['q_N_mm'])==8),None)
        if base:
            for k,u in zip(KEYS,UNITS):check(r['caso'],'linealidad '+k,float(r[k]),float(base[k])*float(r['q_N_mm'])/8,0.01,u)
    with (ROOT/'salidas/verificacion.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=['caso','prueba','valor','referencia','tolerancia','unidad','cumple','observacion']);w.writeheader();w.writerows(rows)
    for data,name,x in [(c,'convergencia','nelem'),(s,'sensibilidad','q_N_mm')]:
        if not data:continue
        fig,axs=plt.subplots(1,3,figsize=(10,3))
        for ax,k,u in zip(axs,[KEYS[0],KEYS[3],KEYS[4]],['mm','MPa','MPa']):
            for ec in sorted(set(float(r['Ec_MPa']) for r in data)):
                group=sorted([r for r in data if float(r['Ec_MPa'])==ec],key=lambda r:float(r[x]));ax.plot([float(r[x]) for r in group],[float(r[k]) for r in group],'o-',label=f'Ec={ec:g} MPa')
            ax.set(xlabel=x,ylabel=k+' ['+u+']');ax.grid(alpha=.3);ax.legend(fontsize=7)
        fig.tight_layout();fig.savefig(ROOT/'informe/figures'/f'{name}.pdf');plt.close(fig)
if __name__=='__main__':main()
