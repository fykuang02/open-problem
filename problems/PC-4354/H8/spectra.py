"""Fourier maxima, fixed contrasts and far pair means in S12-S18."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import numpy as np
from harmonic import require
from source import FILES,read,table


def se(x):
    # Linear observables. SE of equal block means equals delete-block jackknife SE.
    return max(x.reshape(-1,b).mean(1).std(ddof=1)/np.sqrt(len(x)//b)
               for b in (1,2,4,8) if len(x)>=8*b)


def peaks(state,m,u,k):
    L=len(m[k])
    f=np.fft.fft2(m[k].astype(float))
    require(abs(f.imag).max()<2e-6,k)
    f=f.real
    if k=='Cc':
        require(abs(f[0,0])<1e-6,'number')
    if k in u:
        s=np.fft.fft2(u[k].astype(float)).real
        np.testing.assert_allclose(s.mean(0),f,atol=1e-7,rtol=0)
        def err(*terms):
            return se(sum(w*s[:,a,b] for w,(a,b) in terms))
        et='block'
    else:
        i,j=np.indices(f.shape)
        def err(*terms):
            t=sum(w*np.cos(2*np.pi*(a*i+b*j)/L) for w,(a,b) in terms)
            return (abs(t)*m[k+'_err']).sum()
        et='marginal_envelope'
    # Merge only exact inverse pairs. Test both half planes, DC, and Nyquist.
    ix=sorted((q for q in np.ndindex(f.shape) if q<=tuple(-a%L for a in q)),
              key=lambda q:-f[q])
    require(np.isclose(f[ix[0]],f.max()),'global')
    q=(L//8,0) if k=='Cc' else (7*L//16,L//2)
    points=dict(peak=ix[0],runner=ix[1],stripe=q,rot=q[::-1],M=(L//2,L//2),
                left=(q[0]-1,q[1]),right=(q[0]+1,q[1]))
    r=dict(state=state,channel=k,error=et)
    for name,p in points.items():
        r[name+'_ij']=' '.join(map(str,p))
        r[name]=f[p]
        r[name+'_se']=err((1,p))
    for name,p,t in [('gap',ix[0],ix[1]),('contrast',q,q[::-1]),('vs_M',q,points['M'])]:
        r[name]=f[p]-f[t]
        r[name+'_se']=err((1,p),(-1,t))
    r['peak_per_site']=f[ix[0]]/L**2
    r['stripe_per_site']=f[q]/L**2
    r['sum_rule_residual']=m['Cc'][0,0]+4*m['Cs'][0,0]/3-63/64
    print(state,k,ix[0],f[ix[0]],f[q],r['stripe_se'],f[q[::-1]],r['contrast_se'])
    return r,f


def pairs(state,m,o):
    cp,ep=m['Cp'],m['Cp_err']
    if np.isnan(cp).all():
        require(state=='tp0_L32_nnfpeps','pair data')
        return
    L=len(cp)
    x,y=np.indices(cp.shape)
    x,y=np.minimum(x,L-x),np.minimum(y,L-y)
    mask=8*(x*x+y*y)>=L*L
    n=mask.sum()
    require(n==m['Delta_SC2_nvec'] and n in (159,623),'annulus')
    r=dict(state=state,n=n)
    for name,d in [('Q',mask),('along',y>x),('across',x>y),('tie',x==y),
                   ('axis_y',x==0),('axis_x',y==0)]:
        keep=mask&d
        r[name+'_n']=keep.sum()
        r[name]=cp[keep].mean()
        r[name+'_env']=ep[keep].mean()
    np.testing.assert_allclose(r['Q'],m['Delta_SC2_plateau'],rtol=0,atol=1e-10)
    # Panel c values for backflow and fPEPS differ slightly from the supplement.
    r['Q_panel_c']=float(o['Delta_SC2'])
    r['map_minus_panel_c']=r['Q']-r['Q_panel_c']
    require(abs(r['map_minus_panel_c'])<(1e-12 if 'nngpeps' in state else 1e-7),state)
    r['Q_source_se']=float(o['Delta_SC2_err'])
    r['diff']=r['along']-r['across']
    r['diff_env']=r['along_env']+r['across_env']
    print('pair x1e6',*[round(1e6*r[c],3) for c in ('Q','along','across','diff','diff_env')])
    return r


def main(folder=None):
    def csv(name):
        return read('data/fig3_order_params_tp0/panel_'+name+'.csv',folder)
    orders=csv('c_orders')
    energies=csv('a_energy')
    rows,cp,grid=[],[],[]
    for path in FILES:
        if not path.endswith('maps.npz'):
            continue
        m=read(path,folder)
        u=read(path.replace('maps','series'),folder)
        state=str(m['state'])
        L=int(m['L'])
        require(not m['swap_xy'] and m['n_bar']==7/8 and m['U']==8 and m['tprime']==0,state)
        if state=='tp0_L16_bcs':
            state+='_step3999'
        o=orders[state]
        e=energies.get(state,{})
        spectra=[]
        for k in ['Cc','Cs']:
            r,f=peaks(state,m,u,k)
            r['E_site_source']=e.get('E_per_site','')
            r['E_site_source_se']=e.get('E_per_site_err','')
            rows.append(r)
            spectra.append(f)
        for i,j in np.ndindex((L,L)):
            grid.append(dict(state=state,i=i,j=j,charge=spectra[0][i,j],spin=spectra[1][i,j]))
        s=(r['stripe']+r['rot'])/(2*L**2)
        require(abs(s-float(o['M2_str']))<5.1e-7,'M_str')
        v=pairs(state,m,o)
        if v:
            cp.append(v)
    require(len(rows)==14 and len(cp)==6,'input count')
    table('spectra.csv',rows)
    table('pairs.csv',cp)
    table('grid.csv',grid)


if __name__=='__main__':
    main(*sys.argv[1:])
