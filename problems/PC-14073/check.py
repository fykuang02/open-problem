import numpy as np
for L in (5,7,9):
    i=np.arange(L)
    d=abs(i[:,None]-i)
    W=(np.minimum(d,L-d)+np.eye(L))**(-.64)-np.eye(L)
    W/=W[0].sum()
    labels=np.arange(2**L)
    spins=2*((labels[:,None]>>i)%2)-1
    M=spins.mean(axis=1)
    Z=np.zeros((len(labels),)*2)
    for j in i: Z[labels,labels^(1<<j)]=1
    V=np.diag(-.5*((spins@W)*spins).sum(axis=1))
    tau=(W**2).sum()
    polar=V-1.4*Z+1.4*L*np.eye(len(labels))
    num=.5*(L*np.eye(len(labels))-Z)
    gap=np.linalg.eigvalsh(polar-.8*num+.5*tau*np.eye(len(labels)))[0]
    assert gap>=-1e-9
    A=(V-.32*Z)/L
    F=abs(M)<=.46
    e,u=np.linalg.eigh(A)
    wall=np.linalg.eigvalsh(A[F][:,F])[0]
    assert wall>e[0]
    print("L %d  polar bound slack %.6f  wall gap %.6f  ground central mass %.3e"%
          (L,gap,wall-e[0],np.linalg.norm(u[abs(M)<=.23,0])**2))
