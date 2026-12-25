"""Summary of disorder draws. Ratios of sample means, never averages of ratios."""
import numpy as np
import sys

def report(path):
    raw=np.loadtxt(path,skiprows=1,ndmin=2)
    for n in np.unique(raw[:,0]):
        x=raw[raw[:,0]==n]
        assert np.array_equal(x[:,1],np.arange(len(x)))
        op=x[:,2]; closed=x[:,10]
        print('N=%d draws=%d'%(n,len(x)))
        se=op.std(ddof=1)/np.sqrt(len(x))
        print('  open mean %.9g SE %.3g median %.8g largest share %.5f'%(op.mean(),se,np.median(op),op.max()/sum(op)))
        base=op.mean()
        print('  N*mean %.7g N^2*mean %.7g'%(n*base,n*n*base))
        print('  open terms / open mean, first %.6g D %.6g P %.6g DP %.4g A %.6g B %.6g AB %.5g'%tuple(x[:,3:10].mean(axis=0)/base))
        print('  closed mean %.9g median %.8g D/closed %.6g A/closed %.6g'%(closed.mean(),np.median(closed),x[:,11].mean()/closed.mean(),x[:,12].mean()/closed.mean()))
        print('  A count mean %.4f max photon in D %.6g'%(x[:,13].mean(),x[:,14].max()))
        print('  mesh and extrapolation max %.4g %.4g'%(x[:,15].max(),x[:,16].max()))
        print('  full vs closed sample Pearson %.6g rank correlation %.6g'%(np.corrcoef(op,closed)[0,1],np.corrcoef(op.argsort().argsort(),closed.argsort().argsort())[0,1]))
        print('  dominant open draw %d, closed draw %d'%(np.argmax(op),np.argmax(closed)))
        keep=np.arange(len(x))!=op.argmax()
        print('  omit largest open draw, N*mean %.7g D/open %.6g A/open %.6g'%(n*op[keep].mean(),x[keep,4].mean()/op[keep].mean(),x[keep,7].mean()/op[keep].mean()))
        assert np.max(abs(x[:,4]+x[:,5]+x[:,6]-op))<1.e-10
        assert np.max(abs(x[:,7]+x[:,8]+x[:,9]-x[:,4]))<1.e-10

report(sys.argv[1] if len(sys.argv)>1 else 'samples.txt')
