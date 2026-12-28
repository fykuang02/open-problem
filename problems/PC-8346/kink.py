"""Conservative inversion of Fig. 1 red markers. All times are microseconds."""
from math import expm1, log
def success(t,c,tte):
    return -expm1(-c*log(100.)*t/tte)
# epsilon, graphical N band, horizontal position of marker, vertical
# position, cost floor, duration floor. Coordinates for the 180 dpi
# rasterization of PRL 134, 160601 page 3 (origin at upper left).
rows=[
    (.005,560,620,346,219,1000,70),
    (.005,680,740,364,214,1500,70),
    # Exclude 0.75% near N=590: mixed winning times in Fig. 1.
    (.0075,680,740,676,227,400,70),
]
ts=.1
print("eps N interval pixel_x pixel_y T_read T_floor tl_floor c_max ps_max fs_min Gs_max min_long/short min_Gl/Gs")
for eps,lo,hi,x,y,T,tl in rows:
    read=10**((298.5-y)/23.5)
    assert read>T
    c=.75*hi/1322
    ps=success(ts,c,T)
    ratio=success(tl,c,T)/ps
    print(eps,lo,hi,x,y,round(read),T,tl,*('%.8g'%v for v in [c,ps,1-ps,2*ps,ratio,ratio/2]))
    assert ratio/2>297
print("Stress test over retained rows with c=1, T>=400 and tl>=70")
ps=success(ts,1,400)
print("ps ceiling",ps,"Gs ceiling",2*ps,"Gl/Gs floor",.5*success(70,1,400)/ps)
