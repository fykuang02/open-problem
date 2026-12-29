from itertools import product
count=0
for n in range(11):
    for steps in product((-1,1),repeat=n):
        for start in (-1,0,1):
            xs=[start]
            for s in steps:
                xs.append(xs[-1]+s)
            def updates(path,initial):
                w=[initial]
                for z in path:
                    if z%2==0 and z!=w[-1]:
                        w.append(z)
                return w
            f=updates(xs,0)
            h=[z for i,z in enumerate(xs[::-1]) if z%2==0]
            hits=[z for i,z in enumerate(h) if not i or z!=h[i-1]]
            for end in ([xs[-1]] if xs[-1]%2==0 else [xs[-1]-1,xs[-1]+1]):
                r=updates(xs[::-1],end)
                assert hits in (r,r[1:])
                assert abs(f[-1]-sum(steps))<=2
                assert abs(f[-1]+r[-1]-r[0])<=4
                count+=1
print('compatible paths including both endpoint choices',count)
