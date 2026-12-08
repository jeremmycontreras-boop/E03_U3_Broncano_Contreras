"""Referencia Euler-Bernoulli, independiente del solver; unidades N-mm-MPa."""
def seccion(p,Ec):
    """Devuelva ybar_mm y D_N_mm2 usando ambas capas de ancho b."""
    b,hm,hc,Em = (p[k] for k in ['b_mm','hm_mm','hc_mm','Em_MPa'])
    layers=[(Em,hm,hm/2),(Ec,hc,hm+hc/2)]
    ybar=sum(E*b*h*y for E,h,y in layers)/sum(E*b*h for E,h,y in layers)
    D=sum(E*(b*h**3/12+b*h*(y-ybar)**2) for E,h,y in layers)
    return dict(ybar_mm=ybar,D_N_mm2=D)

def referencia(p,q,Ec):
    """Devuelva flecha_mm (magnitud), RAy_N, RBy_N, sx_m_MPa y sx_c_MPa.
    Las tensiones corresponden a x=L/2; y=hm/2 y y=hm+hc/2.
    No use esta funcion para sustituir salidas del solver.
    """
    s=seccion(p,Ec); y,D=s['ybar_mm'],s['D_N_mm2']
    L,hm,hc,Em=(p[k] for k in ['L_mm','hm_mm','hc_mm','Em_MPa'])
    M=q*L**2/8
    return dict(**s,flecha_mm=5*q*L**4/(384*D),RAy_N=q*L/2,RBy_N=q*L/2,
                sx_m_MPa=-Em*M*(hm/2-y)/D,sx_c_MPa=-Ec*M*(hm+hc/2-y)/D)
