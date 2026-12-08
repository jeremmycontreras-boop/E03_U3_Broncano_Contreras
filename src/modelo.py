"""Modelo a completar. Use metodos PyMAPDL en los bloques evaluados."""
import math
from malla_2d import crear_malla, fuerzas_superiores

def propiedades(mapdl,p,Ec):
    """PLANE182, KEYOPT(1)=2, KEYOPT(3)=3, R(1)=b.
    Material 1: Em,num. Material 2: Ec,nuc. Activar TYPE,REAL.
    """
    mapdl.et(1, 'PLANE182')
    mapdl.keyopt(1, 1, 2); mapdl.keyopt(1, 3, 3)
    mapdl.r(1, p['b_mm'])
    mapdl.mp('EX', 1, p['Em_MPa']); mapdl.mp('PRXY', 1, p['num'])
    mapdl.mp('EX', 2, Ec); mapdl.mp('PRXY', 2, p['nuc'])
    mapdl.type(1); mapdl.real(1)

def contorno_y_carga(mapdl,malla,q):
    """UX=UY=0 en A; UY=0 en B. Sin otras restricciones.
    Use fuerzas_superiores para una resultante -q*L. Restaure selecciones.
    """
    mapdl.d(malla.apoyo_a, 'UX', 0); mapdl.d(malla.apoyo_a, 'UY', 0)
    mapdl.d(malla.apoyo_b, 'UY', 0)
    for node, force in fuerzas_superiores(malla,q):
        mapdl.f(int(node), 'FY', float(force))
    mapdl.allsel('ALL')

def extraer(mapdl,malla):
    """POST1 y SET,LAST ya activos. Devuelva:
    u_c_mm, RAy_N, RBy_N, sx_m_MPa, sx_c_MPa.
    Consulte las tensiones S,X en (L/2,hm/2) y (L/2,hm+hc/2), por material.
    No use tensiones maximas en apoyos como cantidad de convergencia.
    Los IDs de consulta estan en malla.consulta_u, consulta_m y consulta_c.
    Ejemplo de consulta: mapdl.get_value('NODE',malla.consulta_u,'U','Y').
    """
    out = dict(u_c_mm=mapdl.get_value('NODE',malla.consulta_u,'U','Y'),
               RAy_N=mapdl.get_value('NODE',malla.apoyo_a,'RF','FY'),
               RBy_N=mapdl.get_value('NODE',malla.apoyo_b,'RF','FY'))
    for mat,node,key in [(1,malla.consulta_m,'sx_m_MPa'),(2,malla.consulta_c,'sx_c_MPa')]:
        mapdl.esel('S','MAT','',mat)
        out[key]=mapdl.get_value('NODE',node,'S','X')
        mapdl.allsel('ALL')
    return out

def ejecutar_caso(mapdl,p,malla_data,q,Ec,log_path):
    mapdl.finish(); mapdl.clear(); mapdl.prep7()
    propiedades(mapdl,p,Ec)
    m=crear_malla(malla_data['nx'],malla_data['nym'],malla_data['nyc'],p['L_mm'],p['hm_mm'],p['hc_mm'])
    # Geometria suministrada: no modifica la definicion mecanica.
    with mapdl.non_interactive:
        for nid,x,y in m.nodos:mapdl.n(int(nid),float(x),float(y),0.)
        for eid,mat,n1,n2,n3,n4 in m.elementos:
            mapdl.mat(int(mat)); mapdl.e(int(n1),int(n2),int(n3),int(n4))
    contorno_y_carga(mapdl,m,q)
    mapdl.allsel('ALL');mapdl.finish();mapdl.slashsolu()
    mapdl.antype('STATIC');mapdl.nlgeom('OFF');mapdl.outres('ALL','ALL')
    response=mapdl.solve()
    log_path.write_text(str(response),encoding='utf-8')
    mapdl.finish();mapdl.post1();mapdl.set('LAST');mapdl.rsys(0);mapdl.allsel('ALL')
    out=extraer(mapdl,m)
    for key in ['u_c_mm','RAy_N','RBy_N','sx_m_MPa','sx_c_MPa']:
        if key not in out or not math.isfinite(float(out[key])):
            raise ValueError('Salida ausente/no finita: '+key)
    mapdl.allsel('ALL');mapdl.finish()
    return dict(out,nelem=len(m.elementos),nnodos=len(m.nodos))
