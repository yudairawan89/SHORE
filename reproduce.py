import numpy as np,pandas as pd,ctypes as ct
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
lib=ct.CDLL(str(Path('solver.so').resolve()))
lib.set_R.argtypes=[ct.c_double];lib.set_R.restype=None
fn=lib.egp_guard;fn.argtypes=[ct.c_int]+[ct.c_void_p]*9;fn.restype=ct.c_int
def loss(p,y):return ((p-y)**2).mean(-1)
def causal_window(x,window=2160,lag=7):
    n=len(x);cs=np.concatenate([np.zeros((1,)+x.shape[1:]),x.cumsum(0)],axis=0)
    stop=np.maximum(0,np.arange(n)-lag+1)
    return cs[stop]-cs[np.maximum(0,stop-window)]
def reproduce(path):
    a=dict(np.load(path));f,j,e,av,ok,I,level,m,h=[a[k] for k in ('F','J','E','a','O','I','lag_level','active','score')]
    n=len(j);clock=np.arange(n)
    known=np.vstack([np.zeros((7,4),bool),ok[:-7]])
    center=level.sum(1)/np.maximum(1,known.sum(1))
    X=np.column_stack([np.ones(n),f,f**2,3*(j-f),3*(e-f),av,center,known.mean(1),level,known,np.sin(clock*np.pi/12),np.cos(clock*np.pi/12)])
    X=np.nan_to_num(X);pred=np.zeros_like(f);labels=I.astype(float)-f[:,None,:]
    for site in range(4):
        A=np.eye(X.shape[1])*40;B=np.zeros((X.shape[1],3));last=0
        for i in range(0,n,48):
            end=max(0,i-6);decay=np.exp(-(end-last)/1440)
            w=ok[last:end,site];u=X[last:end][w];y=labels[last:end,site][w]
            A=decay*A+(1-decay)*40*np.eye(len(A))+u.T@u
            B=decay*B+u.T@y
            beta=np.linalg.solve(A,B);pred[i:i+48]+=X[i:i+48]@beta/4;last=end
        np.testing.assert_allclose(beta,a['coef'][site],atol=1e-9,rtol=0)
    x=np.sort(np.clip(f+.65*np.clip(pred,-.25,.25),0,1),axis=1)[:,::-1].copy()
    d=e-x;num=0.;den=0.
    for s in range(4):
        w=ok[:,s].astype(float);norm=causal_window(w)+48
        num+=causal_window(w*np.mean((I[:,s]-x)*d,1))/norm
        den+=causal_window(w*np.mean(d*d,1))/norm
    b=x+d*np.clip(num/(den+.001),0.,1.)[:,None]
    gap=np.sqrt(loss(j,x));g=m.astype(float);ref=(causal_window(gap*g,168,1)+.05*8)/(causal_window(g,168,1)+8)
    rate=np.clip((gap/(ref+1e-12))**2/7,0,1)*(.25+.75*av)
    args=[np.ascontiguousarray(z,dtype=t) for z,t in zip([j,b,m,I.mean(1),(~ok).sum(1),rate,np.ones(n)],[float,float,np.uint8,float,np.int32,float,float])]
    p=np.empty_like(j);diag=np.zeros((n,20))
    err=fn(n,*[z.ctypes.data for z in args+[p,diag]])
    assert not err
    np.testing.assert_allclose(p[h],a['issued'],atol=1e-8,rtol=0)
    return path.name,loss(p[h],a['y'][h]).mean()
if __name__=='__main__':
    import sys
    lib.set_R(1.0499)
    files=sorted(Path('data').glob('*.npz'))
    if '--single' in sys.argv:print(reproduce(files[0]));sys.exit()
    df=pd.read_csv('index.csv').set_index('file')
    assert len(files)==len(df)==142
    with ProcessPoolExecutor(4) as pool:
        for file,v in pool.map(reproduce,files):
            assert abs(v-df.loc[file,'mse'])<1e-10
    print('PASS',len(df),'final streams')
